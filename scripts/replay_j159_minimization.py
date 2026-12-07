"""Replay restored minimization diagnostics without invoking the native engine."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

import island
from island.workflows import recipe_minimization as diagnostic
from island.workflows.recipe import digest, write_json
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files


def load(path):
    return json.loads(path.read_text())


def inventory(root):
    return {
        p.relative_to(root).as_posix(): digest(p)
        for p in root.rglob("*")
        if p.is_file()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restored", type=Path)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root = args.restored.resolve()
    source = root / "frozen-source"
    if Path(island.__file__).resolve() != source / "src/island/__init__.py":
        raise ValueError("Replay must load the restored frozen package")
    manifest, rows = load(root / "manifest.json"), load(root / "results.json")
    verify_files(source, manifest["provenance"]["source_files"])
    verify_files(source, manifest["helper_sha256"])
    if (
        digest(source / "scripts/validate_j159_minimization.py")
        != manifest["driver_sha256"]
    ):
        raise ValueError("Frozen campaign driver changed")
    if [r["case"] for r in rows] != list(manifest["cases"]):
        raise ValueError("Changed denominator")
    before = inventory(root / "run")
    results = []
    with patch.object(
        diagnostic, "invoke", side_effect=AssertionError("Unexpected native execution")
    ):
        for row in rows:
            if row["status"] != "completed":
                results.append(
                    {
                        "case": row["case"],
                        "replay": False,
                        "reason": "original_engine_or_audit_error",
                    }
                )
                continue
            cfg = manifest["cases"][row["case"]]
            result = diagnostic.run_minimization(
                root / "inputs" / cfg["sample"] / "assignment",
                root / "run" / row["case"],
                RecipeMinimization(**cfg["settings"]),
                lammps=args.lammps,
                kspace_accuracy=cfg["kspace_accuracy"],
                threads=cfg["threads"],
            )
            if result != row["result"]:
                raise ValueError("Restored diagnostic differs")
            results.append(
                {"case": row["case"], "replay": True, "force_status": result["status"]}
            )
    if inventory(root / "run") != before:
        raise ValueError("Replay changed retained artifacts")
    checkpoints = list((root / "run").rglob("checkpoint.json")) + list(
        (root / "inputs").rglob("checkpoint.json")
    )
    for path in checkpoints:
        verify_files(path.parent, load(path))
    probe = root / "energy-force-probe"
    probe_checkpoints = []
    if probe.exists():
        pm, pr, pc = (
            load(probe / f"{n}.json") for n in ("manifest", "results", "receipt")
        )
        verify_files(source, pm["source_files"])
        verify_files(source, pm["helper_sha256"])
        if (
            pc["manifest_sha256"] != digest(probe / "manifest.json")
            or pc["results_sha256"] != digest(probe / "results.json")
            or pm["driver_sha256"]
            != digest(source / "scripts/probe_j159_energy_force.py")
        ):
            raise ValueError("Probe source or results changed")
        probe_checkpoints = list(probe.rglob("checkpoint.json"))
        for path in probe_checkpoints:
            verify_files(path.parent, load(path))
        for row in pr:
            if row != load(probe / "run" / row["case"] / "result.json"):
                raise ValueError("Probe summary differs")
    verify_files(source, manifest["provenance"]["source_files"])
    receipt = {
        "status": "passed",
        "native_invocations": 0,
        "run_files_unchanged": True,
        "verified_checkpoints": len(checkpoints),
        "verified_probe_checkpoints": len(probe_checkpoints),
        "results": results,
    }
    write_json(root / "replay-receipt.json", receipt)
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
