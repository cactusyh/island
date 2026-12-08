"""Compare LAMMPS minimizer line searches on the frozen PE assignments."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from island.epoxy.dynamics import last_frame
from island.workflows.recipe import checkpoint, digest, write_json
from island.workflows.recipe_minimization import run_minimization
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import source_inventory


def cases():
    return {
        f"{sample}-{line}-table0": {
            "sample": sample,
            "line_search": line,
            "table": 0,
            "settings": asdict(
                RecipeMinimization(
                    style="cg",
                    dmax_A=0.08,
                    energy_tolerance=0,
                    force_tolerance_kcal_mol_A=0.1,
                    max_iterations=5000,
                    max_evaluations=20000,
                    require_force_convergence=False,
                )
            ),
            "kspace_accuracy": 1e-5,
            "threads": 2,
        }
        for sample in ("small2026", "small2027", "scale10944")
        for line in ("quadratic", "backtrack", "forcezero")
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    campaign, output = args.campaign.resolve(), args.output.resolve()
    repo = Path(__file__).resolve().parents[1]
    output.mkdir(parents=True, exist_ok=False)
    (output / "run").mkdir()
    executable = Path(args.lammps).resolve()
    manifest = {
        "schema": 1,
        "cases": cases(),
        "driver_sha256": digest(Path(__file__)),
        "source_files": source_inventory(repo),
        "helper_sha256": {
            "scripts/archive_j157.py": digest(repo / "scripts/archive_j157.py"),
            "scripts/validate_j157.py": digest(repo / "scripts/validate_j157.py"),
        },
        "engine_sha256": digest(executable),
        "scope": "fixed assignment CG line-search diagnostic; no MD or production qualification",
    }
    write_json(output / "manifest.json", manifest)
    rows = []
    for name, config in manifest["cases"].items():
        source = campaign / "inputs" / config["sample"] / "assignment"
        verify_files(source, json.loads((source / "checkpoint.json").read_text()))
        out = output / "run" / name
        try:
            result = run_minimization(
                source,
                out,
                RecipeMinimization(**config["settings"]),
                lammps=str(executable),
                kspace_accuracy=config["kspace_accuracy"],
                threads=config["threads"],
                coulomb_table_bits=config["table"],
                line_search=config["line_search"],
            )
            _, xyz0, box0, _, _ = last_frame(out / "minimization/initial.dump")
            _, xyz1, box1, _, _ = last_frame(out / "minimization/minimized.dump")
            if xyz0.shape != xyz1.shape or not (box0 == box1).all():
                raise ValueError("Minimization changed atom inventory or box")
            with checkpoint(out, "audit") as (work, exists):
                if not exists:
                    write_json(
                        work / "geometry.json",
                        {"particles": len(xyz1), "box": box1.tolist()},
                    )
            row = {
                "case": name,
                "status": "completed",
                "sample": config["sample"],
                "line_search": config["line_search"],
                "result": result,
                "checkpoint_sha256": digest(out / "minimization/checkpoint.json"),
            }
        except Exception as exc:  # noqa: BLE001 - preserve fixed denominator
            row = {
                "case": name,
                "status": "engine_or_audit_error",
                "sample": config["sample"],
                "line_search": config["line_search"],
                "error_type": type(exc).__name__,
                "error": str(exc),
            }
        rows.append(row)
        write_json(output / "results.json", rows)
        report = row.get("result", {}).get("minimization", {})
        print(
            name,
            row["status"],
            report.get("stopping_criterion"),
            report.get("system_force_two_norm_kcal_mol_A"),
            flush=True,
        )
    verified = (
        digest(Path(__file__)) == manifest["driver_sha256"]
        and source_inventory(repo) == manifest["source_files"]
        and digest(executable) == manifest["engine_sha256"]
    )
    write_json(
        output / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(output / "manifest.json"),
            "results_sha256": digest(output / "results.json"),
            "completed": sum(row["status"] == "completed" for row in rows),
        },
    )
    if not verified or len(rows) != len(manifest["cases"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
