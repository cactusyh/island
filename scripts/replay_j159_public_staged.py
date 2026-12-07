"""Verify restored staged packing, including reassembly without native execution.

Run with PYTHONPATH pointing to restored/frozen-source/src and its root to check
against the actual archived package. The first successful case and naturally
recovered cases are reassembled byte-for-byte without PACKMOL or chain builds.
"""

import argparse
import shutil
from pathlib import Path
from unittest.mock import patch

import island
from island.workflows import recipe_staged_packing as staged
from island.workflows.recipe import digest, run_recipe, write_json
from island.workflows.recipe_packing import PackingGeometryError
from scripts.archive_j157 import verify_files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restored", type=Path)
    parser.add_argument("--packmol", required=True)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root = args.restored.resolve()
    source = root / "frozen-source"
    if Path(island.__file__).resolve() != source / "src/island/__init__.py":
        raise ValueError("Replay must import the restored frozen package")
    manifest = staged.load(root / "manifest.json")
    verify_files(source, manifest["provenance"]["source_files"])
    original = staged.load(root / "results.json")
    if [r["case"] for r in original] != manifest["cases"]:
        raise ValueError("Restored panel denominator changed")
    first = next((r["case"] for r in original if r["status"] == "passed"), None)
    selected = {first} | {
        r["case"]
        for r in original
        if r["status"] == "passed"
        and (
            r.get("metrics", {}).get("rollbacks")
            or r.get("metrics", {}).get("failure_categories")
        )
    }
    rows = []
    engines = {k: getattr(args, k) for k in ("packmol", "lammps")}
    for row in original:
        run = root / "run" / row["case"]
        raw = staged.load(run / "recipe.json")
        if row["status"] != "passed":
            progress = run / "packing-state/progress.json"
            item = {
                "case": row["case"],
                "original_status": row["status"],
                "replay": False,
                "terminal_budget_preserved": False,
            }
            if progress.exists() and staged.load(progress).get("status") == "exhausted":
                with (
                    patch.object(
                        staged, "place", side_effect=AssertionError("Budget reset")
                    ),
                    patch.object(
                        staged,
                        "_build_chain",
                        side_effect=AssertionError("Budget reset"),
                    ),
                ):
                    try:
                        run_recipe(raw, run, stop_after="packing", **engines)
                    except PackingGeometryError as exc:
                        if "budget exhausted" not in str(exc):
                            raise
                    else:
                        raise ValueError("Exhausted failure became success on replay")
                item["terminal_budget_preserved"] = True
            rows.append(item)
            continue
        before = digest(run / "packing/checkpoint.json")
        if before != row["packing_checkpoint_sha256"]:
            raise ValueError("Restored checkpoint differs from campaign result")
        result = run_recipe(raw, run, stop_after="packing", **engines)
        if (
            result["stage"] != "packing"
            or digest(run / "packing/checkpoint.json") != before
        ):
            raise ValueError("Restored replay changed checkpoint")
        item = {"case": row["case"], "replay": True, "checkpoint_sha256": before}
        if row["case"] in selected:
            saved = run / "saved-packing"
            if saved.exists():
                raise FileExistsError("Use a fresh restored directory for reassembly")
            shutil.move(run / "packing", saved)
            with (
                patch.object(
                    staged,
                    "place",
                    side_effect=AssertionError("Native packing was rerun"),
                ),
                patch.object(
                    staged,
                    "_build_chain",
                    side_effect=AssertionError("Accepted chains were rebuilt"),
                ),
            ):
                run_recipe(
                    raw,
                    run,
                    stop_after="assignment"
                    if row.get("assignment") == "passed"
                    else "packing",
                    **engines,
                )
            item["reassembly_identical"] = (
                digest(run / "packing/checkpoint.json") == before
            )
            if not item["reassembly_identical"]:
                raise ValueError("Journal reassembly changed the final checkpoint")
        rows.append(item)
    checkpoints = list((root / "run").rglob("checkpoint.json"))
    for path in checkpoints:
        verify_files(path.parent, staged.load(path))
    verify_files(source, manifest["provenance"]["source_files"])
    receipt = {
        "status": "passed",
        "frozen_source_verified": True,
        "verified_checkpoints_including_saved_copy": len(checkpoints),
        "results": rows,
    }
    write_json(root / "replay-receipt.json", receipt)
    print(receipt)


if __name__ == "__main__":
    main()
