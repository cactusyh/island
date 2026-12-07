"""Fixed-coordinate directional derivatives at the two frozen PE CG endpoints.

The shifted LJ control changes the cutoff energy convention. It is a diagnostic,
not a new production default or a convergence qualification.
"""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import invoke, last_frame
from island.workflows.recipe import checkpoint, digest, write_json
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import source_inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root, out = args.campaign.resolve(), args.output.resolve()
    repo = Path(__file__).resolve().parents[1]
    engine = Path(shutil.which(args.lammps)).resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out / "run").mkdir()
    steps = [0.0, -1e-2, 1e-2, -1e-3, 1e-3, -1e-4, 1e-4, -1e-5, 1e-5]
    sources = source_inventory(repo)
    script_sha = digest(Path(__file__))
    manifest = {
        "schema": 1,
        "engine_sha256": digest(engine),
        "source_files": sources,
        "driver_sha256": script_sha,
        "helper_sha256": {
            name: digest(repo / name)
            for name in ("scripts/archive_j157.py", "scripts/validate_j157.py")
        },
        "steps_A": steps,
        "threads": 2,
        "direction": "original endpoint F divided by global 3N force norm",
        "baseline_check": {"energy_atol": 1e-7, "force_component_atol": 1e-7},
        "scope": "run 0 only; shifted LJ is an explicit altered-energy control",
        "endpoints": {},
    }
    for sample in ("small2026", "small2027"):
        endpoint = root / "run" / f"{sample}-cg_baseline/minimization"
        verify_files(endpoint, json.loads((endpoint / "checkpoint.json").read_text()))
        manifest["endpoints"][sample] = digest(endpoint / "checkpoint.json")
        shutil.copytree(endpoint, out / "inputs" / sample)
    write_json(out / "manifest.json", manifest)
    summary = []
    for sample in manifest["endpoints"]:
        source = out / "inputs" / sample
        _, xyz, box, _, original_force = last_frame(source / "minimized.dump")
        # last_frame returns coordinates relative to the lower bounds.
        bounds = np.loadtxt(source / "minimized.dump", skiprows=5, max_rows=3)
        xyz += bounds[:, 0]
        direction = original_force / np.linalg.norm(original_force)
        original_energy = float(np.loadtxt(source / "final.txt")[0])
        base_forces = {}
        for accuracy in (1e-5, 1e-7):
            for shifted in (False, True):
                name = f"{sample}-pppm{accuracy:g}-shift{int(shifted)}"
                with checkpoint(out / "run", name) as (work, _):
                    for src, dst in (
                        ("minimized.data", "system.data"),
                        ("system.params", "system.params"),
                    ):
                        shutil.copyfile(source / src, work / dst)
                    commands = []
                    for index, h in enumerate(steps):
                        commands.extend(
                            [
                                "clear",
                                "units real",
                                "atom_style full",
                                "boundary p p p",
                                "read_data system.data",
                                "include system.params",
                                f"pair_modify shift {'yes' if shifted else 'no'}",
                                f"kspace_style pppm {accuracy:.16g}",
                                "neighbor 2 bin",
                                "neigh_modify every 1 delay 0 check yes",
                            ]
                        )
                        for atom, position in enumerate(xyz + h * direction, 1):
                            x, y, z = position
                            commands.append(
                                f"set atom {atom} x {x:.17g} y {y:.17g} z {z:.17g}"
                            )
                        commands.extend(
                            [
                                "thermo_style custom step pe evdwl ecoul elong fnorm",
                                "thermo_modify lost error format float %.16g",
                                "run 0",
                                (
                                    f'print "$(pe:%.16g) $(evdwl:%.16g) $(ecoul:%.16g) '
                                    f'$(elong:%.16g)" file energy-{index}.txt'
                                ),
                                (
                                    f"write_dump all custom force-{index}.dump "
                                    "id x y z vx vy vz fx fy fz modify sort id format float %.16g"
                                ),
                            ]
                        )
                    (work / "probe.in").write_text("\n".join(commands) + "\n")
                    invoke(
                        str(engine),
                        ["-sf", "omp", "-pk", "omp", "2", "-in", "probe.in"],
                        work,
                        "screen.log",
                        isolate=True,
                    )
                    energies = []
                    forces = []
                    for index, h in enumerate(steps):
                        energy = np.loadtxt(work / f"energy-{index}.txt")
                        _, coords, cell, _, force = last_frame(
                            work / f"force-{index}.dump"
                        )
                        delta = coords + bounds[:, 0] - xyz - h * direction
                        delta -= box * np.rint(delta / box)
                        if (
                            not np.isfinite(energy).all()
                            or not np.allclose(cell, box, atol=1e-12, rtol=0)
                            or np.max(np.abs(delta)) > 1e-11
                        ):
                            raise ValueError("Probe geometry or energy invalid")
                        energies.append(energy)
                        forces.append(force)
                    predicted = -float(np.sum(forces[0] * direction))
                    base_forces[(accuracy, shifted)] = forces[0]
                    report = {
                        "case": name,
                        "pppm_accuracy": accuracy,
                        "shifted_lj_control": shifted,
                        "base_energy_kcal_mol": float(energies[0][0]),
                        "predicted_derivative": predicted,
                        "derivatives": [],
                    }
                    if accuracy == 1e-5 and not shifted:
                        ediff = abs(float(energies[0][0]) - original_energy)
                        fdiff = float(np.max(np.abs(forces[0] - original_force)))
                        report["original_endpoint_check"] = {
                            "energy_abs_difference": ediff,
                            "max_force_component_difference": fdiff,
                            "passed": ediff <= 1e-7 and fdiff <= 1e-7,
                        }
                        if not report["original_endpoint_check"]["passed"]:
                            raise ValueError(
                                "run 0 does not reproduce original endpoint"
                            )
                    if shifted:
                        difference = float(
                            np.max(np.abs(forces[0] - base_forces[(accuracy, False)]))
                        )
                        report["shift_control_max_force_difference"] = difference
                        if difference > 1e-10:
                            raise ValueError(
                                "Shift control changed same-coordinate forces"
                            )
                    for index in range(1, len(steps), 2):
                        h = steps[index + 1]
                        central = (energies[index + 1] - energies[index]) / (2 * h)
                        report["derivatives"].append(
                            {
                                "h_A": h,
                                "central_total": float(central[0]),
                                "central_lj": float(central[1]),
                                "central_coul_real": float(central[2]),
                                "central_coul_reciprocal": float(central[3]),
                                "central_minus_force_prediction": float(
                                    central[0] - predicted
                                ),
                                "forward_total": float(
                                    (energies[index + 1][0] - energies[0][0]) / h
                                ),
                                "backward_total": float(
                                    (energies[0][0] - energies[index][0]) / h
                                ),
                            }
                        )
                    write_json(work / "result.json", report)
                summary.append(report)
                print(name, report["derivatives"][-1], flush=True)
    verify_files(repo, sources)
    verify_files(repo, manifest["helper_sha256"])
    if (
        digest(Path(__file__)) != script_sha
        or digest(engine) != manifest["engine_sha256"]
    ):
        raise ValueError("Probe source or engine changed")
    write_json(out / "results.json", summary)
    write_json(
        out / "receipt.json",
        {
            "source_verified_after_run": True,
            "manifest_sha256": digest(out / "manifest.json"),
            "results_sha256": digest(out / "results.json"),
            "completed": len(summary),
            "native_coordinate_evaluations": len(summary) * len(steps),
        },
    )


if __name__ == "__main__":
    main()
