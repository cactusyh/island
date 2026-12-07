"""Frozen public staged-packing panel: PE/PEG/block, two seeds, recovery."""

import argparse
import shutil
import time
from pathlib import Path
from unittest.mock import patch

from island.workflows import recipe_staged_packing as staged
from island.workflows.recipe import digest, run_recipe, write_json
from scripts.validate_j157 import provenance, source_inventory


def recipe(material, seed):
    raw = {
        "architecture": "homopolymer",
        "polymer": {
            "repeat_units": {"A": "*CC*" if material == "PE" else "*CCO*"},
            "dp": 20,
        },
        "chains": 6,
        "seed": seed,
        "density_g_cm3": 0.15,
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "conformation": {"method": "graph_templates"},
        "packing": {
            "strategy": "staged",
            "batch_chains": 2,
            "max_attempts": 2,
            "max_rollbacks": 2,
            "rollback_batches": 1,
            "loops_per_batch": 100,
            "boundary_margin_A": 0.2,
            "packmol_timeout_seconds": None,
        },
    }
    if material == "block":
        raw["architecture"] = "block"
        raw["polymer"] = {
            "repeat_units": {"A": "*CC*", "B": "*CCO*"},
            "blocks": [["A", 10], ["B", 10]],
        }
    return raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packmol", required=True)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    binding = provenance()
    repo = Path(binding["source_root"])
    engines = {
        k: str(Path(shutil.which(getattr(args, k))).resolve())
        for k in ("packmol", "lammps")
    }
    manifest = {
        "provenance": binding,
        "driver_sha256": digest(Path(__file__)),
        "engines": {
            k: {"path": v, "sha256": digest(Path(v))} for k, v in engines.items()
        },
        "cases": [f"{m}-s{s}" for m in ("PE", "PEG", "block") for s in (2026, 2027)],
        "scope": "DP20, 6 chains, geometry and public recovery; no MD qualification",
    }
    write_json(root / "manifest.json", manifest)
    results = []
    for material in ("PE", "PEG", "block"):
        for seed in (2026, 2027):
            name = f"{material}-s{seed}"
            run = root / "run" / name
            raw = recipe(material, seed)
            start = time.monotonic()
            row = {"case": name, "material": material, "seed": seed}
            try:
                if name == "PE-s2026":
                    real_place, calls = staged.place, []

                    def interrupt(*a, _calls=calls, _place=real_place, **kw):
                        _calls.append(len(a[0]))
                        if len(_calls) == 2:
                            raise KeyboardInterrupt(
                                "controlled interruption before second native batch"
                            )
                        return _place(*a, **kw)

                    with patch.object(staged, "place", interrupt):
                        try:
                            run_recipe(raw, run, stop_after="packing", **engines)
                        except KeyboardInterrupt:
                            pass
                        else:
                            raise ValueError("Controlled interruption did not occur")
                    first = run / "packing-state/attempts/attempt-00000/checkpoint.json"
                    before = digest(first)
                    write_json(
                        root / "interruption-status.json",
                        staged.load(run / "status.json"),
                    )
                    run_recipe(raw, run, stop_after="packing", **engines)
                    row["accepted_prefix_preserved"] = digest(first) == before
                    if not row["accepted_prefix_preserved"]:
                        raise ValueError(
                            "Recovery changed the accepted prefix checkpoint"
                        )
                else:
                    run_recipe(raw, run, stop_after="packing", **engines)
                report = staged.load(run / "packing/periodic-geometry.json")
                stats = staged.load(run / "packing/packing-statistics.json")
                journal = staged.load(run / "packing/staged-packing.json")
                attempts = staged.load(run / "packing/packing-attempts.json")
                before = digest(run / "packing/checkpoint.json")
                run_recipe(raw, run, stop_after="packing", **engines)
                if digest(run / "packing/checkpoint.json") != before:
                    raise ValueError("Completed replay changed the packing checkpoint")
                # One case also checks handoff to real GAFF2 assignment.
                if name == "PE-s2026":
                    run_recipe(raw, run, stop_after="assignment", **engines)
                    row["assignment"] = "passed"
                row.update(
                    status="passed",
                    atoms=stats["atoms"],
                    geometry=report["status"],
                    density_g_cm3=report["density_g_cm3"],
                    rigid_placement_max_error_A=report["rigid_placement_max_error_A"],
                    active_batches=len(journal["active"]),
                    attempts=len(attempts),
                    rollbacks=len(journal["rollbacks"]),
                    replay=True,
                    failure_categories=[
                        a["category"] for a in attempts if a["status"] != "accepted"
                    ],
                    packing_checkpoint_sha256=before,
                )
            except Exception as exc:  # noqa: BLE001 - retain the complete fixed denominator
                row.update(
                    status="failed", error_type=type(exc).__name__, error=str(exc)
                )
            row["seconds"] = time.monotonic() - start
            results.append(row)
            write_json(root / "results.json", results)
            print(name, row["status"], round(row["seconds"], 2), flush=True)
    verified = (
        source_inventory(repo) == binding["source_files"]
        and digest(Path(__file__)) == manifest["driver_sha256"]
        and all(
            digest(Path(v["path"])) == v["sha256"] for v in manifest["engines"].values()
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
    if not verified or any(r["status"] != "passed" for r in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
