"""Compare threaded LAMMPS against the archived 100,320-atom serial singlepoint."""

import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import invoke, last_frame
from island.workflows.recipe import digest, write_json
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import provenance, source_inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    source, root, engine = (
        args.source.resolve(),
        args.output.resolve(),
        args.lammps.resolve(),
    )
    binding = provenance()
    repo = Path(binding["source_root"])
    archived = json.loads(
        (
            repo / "docs/evidence/phase_4j159_packmol_scale/archive-manifest.json"
        ).read_text()
    )["assignment-raw.tar.gz"]["members"]
    verify_files(source, archived)
    root.mkdir(parents=True, exist_ok=False)
    driver = Path(__file__).resolve()
    argv = [
        str(engine),
        "-sf",
        "omp",
        "-pk",
        "omp",
        str(args.threads),
        "-nonbuf",
        "-in",
        "singlepoint.in",
    ]
    manifest = {
        "provenance": binding,
        "source": str(source),
        "source_files": archived,
        "driver_sha256": digest(driver),
        "engine": {"path": str(engine), "sha256": digest(engine)},
        "argv": argv,
        "threads": args.threads,
        "energy_absolute_tolerance_kcal_mol": 1e-8,
        "force_absolute_tolerance_kcal_mol_A": 1e-8,
    }
    write_json(root / "manifest.json", manifest)
    result = {"status": "failed"}
    start = time.monotonic()
    try:
        native = source / "singlepoint"
        for name in ("system.data", "system.params", "singlepoint.in"):
            shutil.copyfile(native / name, root / name)
        invoke(argv[0], argv[1:], root, "screen.log", isolate=True)
        old = last_frame(native / "final.dump")
        new = last_frame(root / "final.dump")
        energy = np.loadtxt(root / "energy.txt")
        delta = energy - np.loadtxt(native / "energy.txt")
        force_delta = float(np.max(np.abs(old[4] - new[4])))
        result.update(
            atoms=len(new[1]),
            energy_component_delta_kcal_mol=delta.tolist(),
            max_abs_energy_delta_kcal_mol=float(np.max(np.abs(delta))),
            max_abs_force_delta_kcal_mol_A=force_delta,
            coordinates_unchanged=bool(np.array_equal(old[1], new[1])),
            box_unchanged=bool(np.array_equal(old[2], new[2])),
        )
        if (
            len(new[1]) != 100320
            or not np.isfinite(energy).all()
            or not np.isfinite(new[4]).all()
            or np.max(np.abs(delta)) > manifest["energy_absolute_tolerance_kcal_mol"]
            or force_delta > manifest["force_absolute_tolerance_kcal_mol_A"]
            or not result["coordinates_unchanged"]
            or not result["box_unchanged"]
            or f"set {args.threads} OpenMP thread(s)"
            not in (root / "screen.log").read_text()
        ):
            raise ValueError(
                "Threaded native singlepoint differs from serial reference"
            )
        result["status"] = "passed"
    except (Exception, KeyboardInterrupt) as exc:  # noqa: BLE001 - retain failures
        result.update(error_type=type(exc).__name__, diagnostic=str(exc))
    result["seconds"] = time.monotonic() - start
    write_json(root / "results.json", result)
    verify_files(source, archived)
    verified = (
        source_inventory(repo) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and digest(engine) == manifest["engine"]["sha256"]
    )
    write_json(
        root / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
        },
    )
    print(json.dumps(result), flush=True)
    if not verified or result["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
