"""Test steepest-descent warm starts followed by conjugate-gradient searches."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from island.epoxy.dynamics import last_frame
from island.workflows.recipe import digest, write_json
from island.workflows.recipe_minimization import run_minimization
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import source_inventory


def cases():
    base = {
        "style": "sd",
        "dmax_A": 0.08,
        "energy_tolerance": 0,
        "force_tolerance_kcal_mol_A": 0.1,
        "max_iterations": 5000,
        "max_evaluations": 20000,
        "require_force_convergence": False,
    }
    cg = dict(base, style="cg")
    return {
        f"{sample}-sd-table0-cg-{line}": {
            "sample": sample,
            "line_search": line,
            "sd_settings": asdict(RecipeMinimization(**base)),
            "cg_settings": asdict(RecipeMinimization(**cg)),
            "table": 0,
            "kspace_accuracy": 1e-5,
            "threads": 2,
        }
        for sample in ("small2026", "small2027")
        for line in ("quadratic", "backtrack")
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
        "scope": "fixed assignment SD warm start and CG continuation; no MD",
    }
    write_json(output / "manifest.json", manifest)
    rows = []
    for name, c in manifest["cases"].items():
        source = campaign / "inputs" / c["sample"] / "assignment"
        verify_files(source, json.loads((source / "checkpoint.json").read_text()))
        base = output / "run" / name
        try:
            sd = run_minimization(
                source,
                base / "sd",
                RecipeMinimization(**c["sd_settings"]),
                lammps=str(exe),
                kspace_accuracy=c["kspace_accuracy"],
                threads=c["threads"],
                coulomb_table_bits=c["table"],
            )
            cg = run_minimization(
                source,
                base / "cg",
                RecipeMinimization(**c["cg_settings"]),
                lammps=str(exe),
                kspace_accuracy=c["kspace_accuracy"],
                threads=c["threads"],
                coulomb_table_bits=c["table"],
                line_search=c["line_search"],
                start_from=base / "sd",
            )
            _, xyz0, box0, _, _ = last_frame(base / "cg/minimization/initial.dump")
            _, xyz1, box1, _, _ = last_frame(base / "cg/minimization/minimized.dump")
            if xyz0.shape != xyz1.shape or not (box0 == box1).all():
                raise ValueError("changed atom inventory or box")
            row = {
                "case": name,
                "status": "completed",
                "sample": c["sample"],
                "line_search": c["line_search"],
                "sd": sd,
                "cg": cg,
                "sd_checkpoint_sha256": digest(
                    base / "sd/minimization/checkpoint.json"
                ),
                "cg_checkpoint_sha256": digest(
                    base / "cg/minimization/checkpoint.json"
                ),
            }
        except Exception as exc:  # noqa: BLE001 - preserve fixed denominator
            row = {
                "case": name,
                "status": "engine_or_audit_error",
                "sample": c["sample"],
                "line_search": c["line_search"],
                "error_type": type(exc).__name__,
                "error": str(exc),
            }
        rows.append(row)
        write_json(output / "results.json", rows)
        m = row.get("cg", {}).get("minimization", {})
        print(
            name,
            row["status"],
            m.get("stopping_criterion"),
            m.get("system_force_two_norm_kcal_mol_A"),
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
