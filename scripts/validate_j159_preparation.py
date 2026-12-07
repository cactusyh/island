"""Frozen small/scale preparation trial, reusing an audited packing checkpoint."""

import argparse
import json
import time
from itertools import pairwise
from pathlib import Path

from island.workflows.recipe import digest, run_recipe, write_json
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_reuse import reuse_packing
from scripts.archive_j157 import verify_files
from scripts.check_j159_continuation import compare_frames, first_frame
from scripts.validate_j157 import provenance, source_inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", type=Path, required=True)
    parser.add_argument("--packmol", type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = args.source.resolve()
    raw = json.loads((source / "recipe.json").read_text())
    raw["compression"] = {
        "density_targets_g_cm3": [0.20, 0.25],
        "steps_per_stage": 5000,
    }
    raw["md"] = {
        "timestep_fs": 0.25,
        "nvt_steps": 2000,
        "npt_steps": 2000,
        "sample_every": 250,
        "segment_steps": 2000,
        "lammps_threads": 2,
        "minimization": {
            "style": "cg",
            "dmax_A": 0.08,
            "energy_tolerance": 0,
            "force_tolerance_kcal_mol_A": 0.1,
            "max_iterations": 5000,
            "max_evaluations": 20000,
            "require_force_convergence": False,
        },
        "preparation": {
            "initial_hold_steps": 10000,
            "compression_hold_steps": 5000,
            "window_samples": 20,
            "temperature_tolerance_k": 15,
            "require_temperature": True,
        },
    }
    cfg = PolymerRecipe.from_dict(raw)
    binding = provenance()
    driver = Path(__file__).resolve()
    engines = {k: getattr(args, k).resolve() for k in ("lammps", "packmol")}
    manifest = {
        "source": str(source),
        "recipe": cfg.payload(),
        "provenance": binding,
        "driver_sha256": digest(driver),
        "helper_sha256": {
            name: digest(driver.with_name(name))
            for name in ("archive_j157.py", "check_j159_continuation.py")
        },
        "source_packing_sha256": digest(source / "packing/checkpoint.json"),
        "engines": {
            k: {"path": str(v), "sha256": digest(v)} for k, v in engines.items()
        },
    }
    write_json(root / "manifest.json", manifest)
    started = time.monotonic()
    record = {"status": "failed", "calls": []}
    run = root / "run"
    try:
        reuse_packing(source, run, cfg)
        for target, expected in (
            ("thermalization", "thermalization"),
            ("compression", "compression-hold-0001"),
            ("npt", "npt"),
        ):
            before = {
                str(p.relative_to(run)): digest(p)
                for p in run.glob("*/checkpoint.json")
            }
            call_start = time.monotonic()
            result = run_recipe(cfg, run, stop_after=target, **engines)
            record["calls"].append(
                {
                    "target": target,
                    "result": result,
                    "seconds": time.monotonic() - call_start,
                }
            )
            if result != {"status": "paused", "stage": expected}:
                raise ValueError(
                    "Preparation stopped before requested target: " + str(result)
                )
            if any(digest(run / name) != sha for name, sha in before.items()):
                raise ValueError("Continuation changed an accepted checkpoint")
        stages = [
            "nvt",
            "thermalization",
            "compression-0001",
            "compression-hold-0001",
            "compression-0002",
            "compression-hold-0002",
            "npt",
        ]
        boundaries = []
        for previous, current in pairwise(stages):
            parent, child = run / previous, run / current
            if digest(parent / "final.restart") != digest(child / "start.restart"):
                raise ValueError("Restart bytes changed")
            comparison = compare_frames(
                first_frame(parent / "final.dump"),
                first_frame(child / "trajectory.lammpstrj"),
            )
            boundaries.append(
                {
                    "parent": previous,
                    "child": current,
                    "restart_bytes_identical": True,
                    **comparison,
                }
            )
        before = {
            str(p.relative_to(run)): digest(p) for p in run.glob("*/checkpoint.json")
        }
        if run_recipe(cfg, run, stop_after="npt", **engines) != {
            "status": "paused",
            "stage": "npt",
        }:
            raise ValueError("Completed target did not replay")
        if before != {
            str(p.relative_to(run)): digest(p) for p in run.glob("*/checkpoint.json")
        }:
            raise ValueError("Replay changed checkpoints")
        for checkpoint in run.glob("*/checkpoint.json"):
            verify_files(checkpoint.parent, json.loads(checkpoint.read_text()))
        record.update(
            status="passed",
            replay_unchanged=True,
            boundaries=boundaries,
            checkpoints=before,
            minimization=json.loads((run / "nvt/minimization.json").read_text()),
            holds={
                n: json.loads((run / n / "preparation.json").read_text())["assessment"]
                for n in stages
                if "hold" in n or n == "thermalization"
            },
            endpoints={
                n: json.loads((run / n / "result.json").read_text()) for n in stages
            },
            equilibrium="unmeasured",
            physical_validation="unmeasured",
        )
    except (Exception, KeyboardInterrupt) as exc:  # noqa: BLE001 - preserve negative outcomes
        record.update(error_type=type(exc).__name__, diagnostic=str(exc))
    record["seconds"] = time.monotonic() - started
    write_json(root / "results.json", record)
    verified = (
        source_inventory(Path(binding["source_root"])) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and all(
            digest(driver.with_name(name)) == sha
            for name, sha in manifest["helper_sha256"].items()
        )
        and digest(source / "packing/checkpoint.json")
        == manifest["source_packing_sha256"]
        and all(
            digest(v) == manifest["engines"][k]["sha256"] for k, v in engines.items()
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
    print(json.dumps(record, indent=2))
    if not verified or record["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
