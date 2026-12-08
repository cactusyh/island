"""Standalone, checksummed minimization diagnostics on an existing assignment.

No packing, parameter assignment, thermal velocities or MD are performed. The
explicit numerical settings are independent of the source run's MD protocol.
"""

import argparse
import fcntl
import json
import math
import re
import shutil
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import invoke, last_frame

from .recipe import checkpoint, digest, write_json
from .recipe_model import load_execution
from .recipe_preparation import RecipeMinimization, minimization_record


def run_minimization(
    source,
    directory,
    settings,
    *,
    lammps="lmp",
    kspace_accuracy=1e-5,
    threads=1,
    sample_every=50,
    coulomb_table_bits=None,
    kspace_differentiation=None,
    line_search=None,
    start_from=None,
):
    """Return diagnostics; a completed unconverged solver stays unconverged.

    Each directory binds the exact input/engine/settings. Failed native runs are
    retained by the shared checkpoint mechanism. A strict force gate still raises
    before a successful diagnostic checkpoint can be committed.
    """
    source, out = Path(source).resolve(), Path(directory).resolve()
    if out.is_relative_to(source):
        raise ValueError("Diagnostic output must be outside the source assignment")
    if not isinstance(settings, RecipeMinimization):
        raise ValueError("settings requires RecipeMinimization")
    if (
        type(kspace_accuracy) not in (int, float)
        or not math.isfinite(kspace_accuracy)
        or not 0 < kspace_accuracy < 1
    ):
        raise ValueError("kspace_accuracy must be finite in (0, 1)")
    for name, value in (("threads", threads), ("sample_every", sample_every)):
        if type(value) is not int or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    if coulomb_table_bits is not None and (
        type(coulomb_table_bits) is not int
        or coulomb_table_bits not in (0, *range(8, 17))
    ):
        raise ValueError("coulomb_table_bits must be 0 or an integer from 8 to 16")
    if kspace_differentiation is not None and kspace_differentiation not in (
        "ik",
        "ad",
    ):
        raise ValueError("kspace_differentiation must be ik or ad")
    if line_search is not None and line_search not in (
        "quadratic",
        "backtrack",
        "forcezero",
    ):
        raise ValueError("line_search must be quadratic, backtrack or forcezero")
    if not (source / "checkpoint.json").is_file():
        raise ValueError("A complete assignment checkpoint is required")
    with checkpoint(source.parent, source.name):
        pass
    executable = shutil.which(str(lammps))
    if executable is None:
        raise FileNotFoundError(lammps)
    executable = Path(executable).resolve()
    params = (source / "system.params").read_text()
    if not re.search(r"(?m)^pair_style\s+\S*/long\b", params):
        raise ValueError(
            "Diagnostic currently requires a long-range Coulomb pair style"
        )
    numerical_overrides = {}
    numerical_commands = []
    if coulomb_table_bits is not None:
        if not re.search(r"(?m)^pair_style\s+lj/cut/coul/long\s", params):
            raise ValueError("Coulomb table diagnostic requires lj/cut/coul/long")
        numerical_overrides["coulomb_table_bits"] = coulomb_table_bits
        numerical_commands.append(f"pair_modify table {coulomb_table_bits}")
    if kspace_differentiation is not None:
        numerical_overrides["kspace_differentiation"] = kspace_differentiation
        numerical_commands.append(f"kspace_modify diff {kspace_differentiation}")
    if line_search is not None:
        numerical_overrides["line_search"] = line_search
    inputs = {name: source / name for name in ("system.data", "system.params")}
    binding = {
        "schema": 1,
        "source_checkpoint_sha256": digest(source / "checkpoint.json"),
        "input_sha256": {
            n: digest(source / n) for n in ("system.data", "system.params")
        },
        "source_execution": load_execution(source),
        "settings": asdict(settings),
        "kspace_accuracy": kspace_accuracy,
        "threads": threads,
        "sample_every": sample_every,
        "engine_sha256": digest(executable),
        "scope": "minimization_only; equilibrium and physical validation unmeasured",
    }
    if start_from is not None:
        parent = Path(start_from).resolve()
        if out.is_relative_to(parent):
            raise ValueError("Restart output must be outside its parent diagnostic")
        for stage in ("binding", "minimization"):
            if not (parent / stage / "checkpoint.json").is_file():
                raise ValueError("Restart requires completed diagnostic checkpoints")
            with checkpoint(parent, stage):
                pass
        previous = json.loads((parent / "binding/binding.json").read_text())
        result = json.loads((parent / "minimization/result.json").read_text())
        if (
            previous["source_checkpoint_sha256"] != binding["source_checkpoint_sha256"]
            or previous["source_execution"] != binding["source_execution"]
            or result["binding_sha256"] != digest(parent / "binding/checkpoint.json")
            or digest(parent / "minimization/system.params")
            != digest(source / "system.params")
        ):
            raise ValueError(
                "Restart diagnostic belongs to a different source assignment"
            )
        inputs["system.data"] = parent / "minimization/minimized.data"
        binding["input_sha256"] = {name: digest(path) for name, path in inputs.items()}
        binding["restart_from"] = {
            "binding_sha256": digest(parent / "binding/checkpoint.json"),
            "minimization_sha256": digest(parent / "minimization/checkpoint.json"),
        }
    # Keep legacy bindings byte-compatible when neither override is requested.
    if numerical_overrides:
        binding["numerical_overrides"] = numerical_overrides
    if (
        out.exists()
        and not (out / "binding").exists()
        and any(p.name != ".lock" for p in out.iterdir())
    ):
        raise ValueError("Unbound diagnostic output must be empty")
    out.mkdir(parents=True, exist_ok=True)
    with (out / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with checkpoint(out, "binding") as (work, exists):
            if exists:
                if json.loads((work / "binding.json").read_text()) != binding:
                    raise ValueError("Minimization diagnostic binding changed")
            else:
                write_json(work / "binding.json", binding)
        with checkpoint(out, "minimization") as (work, exists):
            if not exists:
                for name, sha in binding["input_sha256"].items():
                    shutil.copyfile(inputs[name], work / name)
                    if digest(work / name) != sha:
                        raise ValueError("Source changed while copying")
                columns = "id x y z vx vy vz fx fy fz"
                minimize = settings.commands()
                if line_search is not None:
                    minimize = minimize.replace(
                        "\nminimize ", f"\nmin_modify line {line_search}\nminimize ", 1
                    )
                script = f"""units real
atom_style full
boundary p p p
read_data system.data
include system.params
kspace_style pppm {kspace_accuracy:.16g}
{chr(10).join(numerical_commands)}
neighbor 2 bin
neigh_modify every 1 delay 0 check yes
thermo {sample_every}
thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong fnorm fmax
thermo_modify lost error flush yes format float %.16g
run 0
write_dump all custom initial.dump {columns} modify sort id format float %.16g
print "$(pe:%.16g) $(fnorm:%.16g) $(fmax:%.16g)" file initial.txt
{minimize}
print "$(pe:%.16g) $(fnorm:%.16g) $(fmax:%.16g)" file final.txt
write_data minimized.data nocoeff
"""
                (work / "minimize.in").write_text(script)
                args = ["-nonbuf", "-in", "minimize.in"]
                if threads > 1:
                    args = ["-sf", "omp", "-pk", "omp", str(threads), *args]
                write_json(work / "resources.json", {"argv": [str(executable), *args]})
                start = time.monotonic()
                try:
                    invoke(str(executable), args, work, "screen.log", isolate=True)
                except (Exception, KeyboardInterrupt):
                    minimization_record(work, settings, engine_completed=False)
                    raise
                report = minimization_record(work, settings, engine_completed=True)
                if not report["complete"]:
                    raise ValueError("Native minimization report is incomplete")
                if (
                    settings.require_force_convergence
                    and not report["force_tolerance_reached"]
                ):
                    raise ValueError(
                        "Independent force check rejected strict minimization"
                    )
                initial, final = (
                    np.loadtxt(work / name) for name in ("initial.txt", "final.txt")
                )
                if any(
                    a.shape != (3,) or not np.isfinite(a).all()
                    for a in (initial, final)
                ):
                    raise ValueError("Incomplete energy/force diagnostics")
                if not np.isclose(
                    final[1],
                    report["system_force_two_norm_kcal_mol_A"],
                    rtol=1e-10,
                    atol=1e-12,
                ):
                    raise ValueError("Native and independent force norms disagree")
                _, xyz0, box0, _, _ = last_frame(work / "initial.dump")
                _, xyz1, box1, _, _ = last_frame(work / "minimized.dump")
                if xyz0.shape != xyz1.shape or not np.array_equal(box0, box1):
                    raise ValueError("Minimization changed atom inventory or box")
                result = {
                    "binding_sha256": digest(out / "binding/checkpoint.json"),
                    "status": "force_converged"
                    if report["force_tolerance_reached"]
                    else "force_not_converged",
                    "engine_completed": True,
                    "minimization": report,
                    "initial_energy_kcal_mol": float(initial[0]),
                    "final_energy_kcal_mol": float(final[0]),
                    "energy_change_kcal_mol": float(final[0] - initial[0]),
                    "energy_nonincrease": bool(final[0] <= initial[0] + 1e-8),
                    "initial_force_two_norm_kcal_mol_A": float(initial[1]),
                    "box_unchanged": True,
                    "particles": len(xyz0),
                    "seconds": time.monotonic() - start,
                    "equilibrium": "unmeasured",
                    "physical_validation": "unmeasured",
                }
                write_json(work / "result.json", result)
        result = json.loads((out / "minimization/result.json").read_text())
        if result["binding_sha256"] != digest(out / "binding/checkpoint.json"):
            raise ValueError("Minimization result binding changed")
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--settings", type=Path, required=True)
    parser.add_argument("--lammps", required=True)
    parser.add_argument("--kspace-accuracy", type=float, default=1e-5)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--coulomb-table-bits", type=int)
    parser.add_argument("--kspace-differentiation", choices=("ik", "ad"))
    parser.add_argument(
        "--line-search", choices=("quadratic", "backtrack", "forcezero")
    )
    parser.add_argument("--start-from", type=Path)
    args = parser.parse_args()
    result = run_minimization(
        args.assignment,
        args.output,
        RecipeMinimization(**json.loads(args.settings.read_text())),
        lammps=args.lammps,
        kspace_accuracy=args.kspace_accuracy,
        threads=args.threads,
        coulomb_table_bits=args.coulomb_table_bits,
        kspace_differentiation=args.kspace_differentiation,
        line_search=args.line_search,
        start_from=args.start_from,
    )
    print(json.dumps(result, indent=2))
    if result["status"] != "force_converged":
        raise SystemExit(2)


if __name__ == "__main__":
    main()
