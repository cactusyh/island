"""Measure indexed assignment against a checksummed native scale reference."""

import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import invoke, last_frame
from island.workflows.recipe import checkpoint, digest, run_recipe, write_json
from island.workflows.recipe_reuse import reuse_packing
from scripts.validate_j157 import provenance, source_inventory


def load(path):
    return json.loads(path.read_text())


def evaluate(assignment, out, lammps, seed):
    out.mkdir()
    for name in ("system.data", "system.params"):
        shutil.copyfile(assignment / name, out / name)
    perturb = (
        ""
        if seed == 0
        else f"displace_atoms all random 0.02 0.02 0.02 {seed} units box"
    )
    (out / "singlepoint.in").write_text(f"""units real
atom_style full
boundary p p p
read_data system.data
include system.params
kspace_style pppm 1e-5
neighbor 2 bin
neigh_modify every 1 delay 0 check yes
{perturb}
thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong
thermo_modify norm no
run 0
print "$(pe:%.16g) $(ebond:%.16g) $(eangle:%.16g) $(edihed:%.16g) $(eimp:%.16g) $(evdwl:%.16g) $(ecoul:%.16g) $(elong:%.16g)" file energy.txt
write_dump all custom final.dump id x y z vx vy vz fx fy fz modify sort id format float %.16g
""")
    invoke(lammps, ["-nonbuf", "-in", "singlepoint.in"], out, "screen.log")
    _, xyz, box, _, forces = last_frame(out / "final.dump")
    energy = np.loadtxt(out / "energy.txt")
    if not np.isfinite(energy).all():
        raise ValueError("Nonfinite singlepoint energy")
    return energy, forces, xyz, box


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packmol", type=Path, required=True)
    parser.add_argument("--lammps", type=Path, required=True)
    args = parser.parse_args()
    source, root = args.source.resolve(), args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    raw = load(source / "recipe.json")
    engines = {k: getattr(args, k).resolve() for k in ("packmol", "lammps")}
    binding = provenance()
    driver = Path(__file__).resolve()
    manifest = {
        "source": str(source),
        "recipe": raw,
        "provenance": binding,
        "driver_sha256": digest(driver),
        "engines": {
            k: {"path": str(p), "sha256": digest(p)} for k, p in engines.items()
        },
        "reference_checkpoints": {
            name: digest(source / name / "checkpoint.json")
            for name in ("packing", "assignment", "field")
        },
        "force_tolerance_kcal_mol_A": 1e-8,
        "energy_tolerance_kcal_mol": 1e-8,
        "perturbation_seeds": [0, 2026, 2027],
    }
    write_json(root / "manifest.json", manifest)
    record = {"status": "failed", "singlepoints": []}
    try:
        for name in manifest["reference_checkpoints"]:
            with checkpoint(source, name) as (_, exists):
                if not exists:
                    raise ValueError("Missing native reference")
        out = root / "indexed"
        reuse_packing(source, out, raw)
        started = time.monotonic()
        run_recipe(raw, out, stop_after="assignment", **engines)
        record["assignment_call_seconds"] = time.monotonic() - started
        reference = load(source / "assignment/assignment.json")
        actual = load(out / "assignment/assignment.json")
        implementation = actual.pop("topology_implementation")
        record["topology_implementation"] = implementation
        if implementation["algorithm"] != "indexed-v1" or actual != reference:
            raise ValueError("Assignment parameters, charges, map or model differ")
        record["identical_assignment_report_except_implementation"] = True
        record["byte_equal_files"] = {}
        for name in ("system.data", "system.params", "site-map.json"):
            expected = digest(source / "assignment" / name)
            if digest(out / "assignment" / name) != expected:
                raise ValueError(f"Native export changed: {name}")
            record["byte_equal_files"][name] = expected
        print("assignment", record["assignment_call_seconds"], flush=True)
        for seed in manifest["perturbation_seeds"]:
            before = evaluate(
                source / "assignment",
                root / f"native-sp-{seed}",
                engines["lammps"],
                seed,
            )
            after = evaluate(
                out / "assignment", root / f"indexed-sp-{seed}", engines["lammps"], seed
            )
            de = float(np.max(np.abs(before[0] - after[0])))
            df = float(np.max(np.abs(before[1] - after[1])))
            if not np.array_equal(before[2], after[2]) or not np.array_equal(
                before[3], after[3]
            ):
                raise ValueError("Singlepoints used different geometry")
            if de > 1e-8 or df > 1e-8:
                raise ValueError("Singlepoint energy or force differs")
            record["singlepoints"].append(
                {
                    "seed": seed,
                    "max_energy_difference_kcal_mol": de,
                    "max_force_difference_kcal_mol_A": df,
                    "native_energy_components_kcal_mol": before[0].tolist(),
                }
            )
        saved = digest(out / "assignment/checkpoint.json")
        started = time.monotonic()
        run_recipe(raw, out, stop_after="assignment", **engines)
        record["replay_seconds"] = time.monotonic() - started
        if digest(out / "assignment/checkpoint.json") != saved:
            raise ValueError("Assignment replay changed its checkpoint")
        record.update(status="passed", assignment_replay_unchanged=True)
    except Exception as exc:  # noqa: BLE001 - preserve failed trials
        record.update(error_type=type(exc).__name__, diagnostic=str(exc))
    write_json(root / "results.json", record)
    verified = (
        source_inventory(Path(binding["source_root"])) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and all(
            digest(p) == manifest["engines"][k]["sha256"] for k, p in engines.items()
        )
        and all(
            digest(source / name / "checkpoint.json") == sha
            for name, sha in manifest["reference_checkpoints"].items()
        )
    )
    write_json(
        root / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
        },
    )
    print(record["status"], record.get("diagnostic", ""), flush=True)
    if record["status"] != "passed" or not verified:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
