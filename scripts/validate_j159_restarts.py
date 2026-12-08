"""Test repeated CG restarts from retained minimized checkpoints."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from island.workflows.recipe import digest, write_json
from island.workflows.recipe_minimization import run_minimization
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import source_inventory


def cases():
    cfg = asdict(
        RecipeMinimization(
            style="cg",
            dmax_A=0.08,
            energy_tolerance=0,
            force_tolerance_kcal_mol_A=0.1,
            max_iterations=5000,
            max_evaluations=20000,
            require_force_convergence=False,
        )
    )
    return {
        sample: {
            "sample": sample,
            "settings": cfg,
            "line_search": "backtrack",
            "table": 0,
            "stages": 4,
            "kspace_accuracy": 1e-5,
            "threads": 2,
        }
        for sample in ("small2026", "small2027")
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("campaign", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--lammps", required=True)
    a = p.parse_args()
    campaign, output = a.campaign.resolve(), a.output.resolve()
    repo = Path(__file__).resolve().parents[1]
    output.mkdir(parents=True, exist_ok=False)
    (output / "run").mkdir()
    exe = Path(a.lammps).resolve()
    manifest = {
        "schema": 1,
        "cases": cases(),
        "driver_sha256": digest(Path(__file__)),
        "source_files": source_inventory(repo),
        "helper_sha256": {
            "scripts/archive_j157.py": digest(repo / "scripts/archive_j157.py"),
            "scripts/validate_j157.py": digest(repo / "scripts/validate_j157.py"),
        },
        "engine_sha256": digest(exe),
        "scope": "repeated CG backtrack restarts; no MD",
    }
    write_json(output / "manifest.json", manifest)
    rows = []
    for sample, c in manifest["cases"].items():
        source = campaign / "inputs" / sample / "assignment"
        verify_files(source, json.loads((source / "checkpoint.json").read_text()))
        parent = None
        stages = []
        try:
            for i in range(c["stages"]):
                out = output / "run" / sample / f"stage-{i:02d}"
                kwargs = {
                    "lammps": str(exe),
                    "kspace_accuracy": c["kspace_accuracy"],
                    "threads": c["threads"],
                    "coulomb_table_bits": c["table"],
                    "line_search": c["line_search"],
                }
                if parent is not None:
                    kwargs["start_from"] = parent
                result = run_minimization(
                    source, out, RecipeMinimization(**c["settings"]), **kwargs
                )
                stages.append(
                    {
                        "stage": i,
                        "result": result,
                        "checkpoint_sha256": digest(
                            out / "minimization/checkpoint.json"
                        ),
                    }
                )
                parent = out
            row = {"case": sample, "status": "completed", "stages": stages}
        except Exception as exc:  # noqa: BLE001 - preserve fixed denominator
            row = {
                "case": sample,
                "status": "engine_or_audit_error",
                "error_type": type(exc).__name__,
                "error": str(exc),
                "stages": stages,
            }
        rows.append(row)
        write_json(output / "results.json", rows)
        print(
            sample,
            row["status"],
            [
                (
                    s["stage"],
                    s["result"]["minimization"]["stopping_criterion"],
                    s["result"]["minimization"]["system_force_two_norm_kcal_mol_A"],
                )
                for s in stages
            ],
            flush=True,
        )
    verified = (
        digest(Path(__file__)) == manifest["driver_sha256"]
        and source_inventory(repo) == manifest["source_files"]
        and digest(exe) == manifest["engine_sha256"]
    )
    write_json(
        output / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(output / "manifest.json"),
            "results_sha256": digest(output / "results.json"),
            "completed": sum(r["status"] == "completed" for r in rows),
        },
    )
    raise SystemExit(0 if verified and len(rows) == len(manifest["cases"]) else 1)


if __name__ == "__main__":
    main()
