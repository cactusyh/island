"""Measure the fixed DP100/500 periodic packing panel with bounded PACKMOL attempts."""

import argparse
import fcntl
import itertools
import json
import math
import os
import resource
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from island.workflows.recipe import checkpoint, digest, write_json
from scripts.validate_j157 import provenance, recipe, source_inventory

KINDS = ("PE", "PEG", "PEEK", "block", "comb", "star")
ROOT = Path(__file__).resolve().parents[1]


def cases(dps):
    # Start the largest cases first so they can run alongside the smaller cases.
    return [
        {
            "id": f"{kind}-dp{dp}-d{density:g}-s{seed}",
            "kind": kind,
            "dp": dp,
            "density_g_cm3": density,
            "seed": seed,
        }
        for kind, dp, density, seed in itertools.product(
            ("PEEK", "star", "comb", "block", "PEG", "PE"),
            sorted(dps, reverse=True),
            (0.15, 0.6),
            (2026, 2027, 2028),
        )
    ]


def load(path):
    return json.loads(path.read_text())


def worker(work, manifest):
    from island.workflows.recipe_chains import pack_chains
    from island.workflows.recipe_config import PolymerRecipe

    case = load(work / "case.json")
    packmol = manifest["packmol"]["path"]
    result = {**case, "status": "failed"}
    started = time.monotonic()
    try:
        with checkpoint(work, "packing") as (trial, exists):
            if not exists:
                pack_chains(
                    PolymerRecipe.from_dict(load(work / "recipe.json")), trial, packmol
                )
        report = load(work / "packing/periodic-geometry.json")
        if report["status"] != "passed" or not report["site_map_checked"]:
            raise ValueError(
                "Packing checkpoint lacks accepted geometry or site mapping"
            )
        result.update(
            status="passed",
            geometry=report,
            packing=load(work / "packing/packing-statistics.json"),
            attempts=load(work / "packing/packing-attempts.json"),
            checkpoint_sha256=digest(work / "packing/checkpoint.json"),
        )
    except Exception as exc:  # noqa: BLE001 - retain failed observations in denominator
        failed = sorted(
            work.glob("failed-packing-*"), key=lambda p: p.stat().st_mtime_ns
        )
        attempts_path = failed[-1] / "packing-attempts.json" if failed else None
        attempts = (
            load(attempts_path) if attempts_path and attempts_path.exists() else []
        )
        result.update(
            error_type=type(exc).__name__,
            error=str(exc),
            category=attempts[-1]["category"] if attempts else "workflow_error",
            attempts=attempts,
        )
    result.update(
        seconds=time.monotonic() - started,
        peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    )
    write_json(work / "result.json", result)


def run_case(output, case, manifest):
    work = output / case["id"]
    work.mkdir(exist_ok=True)
    payload = recipe(case["kind"], case["dp"], case["seed"])
    payload.update(
        chains=2, density_g_cm3=case["density_g_cm3"], packing=manifest["packing"]
    )
    for name, record in (("case", case), ("recipe", payload)):
        path = work / f"{name}.json"
        if path.exists() and load(path) != record:
            raise ValueError(f"Saved {name} changed: {work}")
        write_json(path, record)
    result = work / "result.json"
    if result.exists():
        row = load(result)
        if any(row.get(k) != value for k, value in case.items()):
            raise ValueError(f"Saved result does not match the case: {work}")
        if row["status"] == "passed":
            with checkpoint(work, "packing") as (stage, exists):
                if (
                    not exists
                    or digest(stage / "checkpoint.json") != row["checkpoint_sha256"]
                ):
                    raise ValueError(f"Saved packing checkpoint changed: {work}")
        return row
    # Preserve any incomplete worker directory before retrying an interrupted run.
    for path in work.glob(".packing-*"):
        path.rename(work / f"interrupted-{path.name.removeprefix('.')}")
    with (work / f"worker-{time.time_ns()}.log").open("w") as log:
        done = subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "--worker", str(work)],
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if done.returncode != 0 or not result.exists():
        row = {
            **case,
            "status": "failed",
            "category": "worker_exit",
            "returncode": done.returncode,
        }
        write_json(result, row)
        return row
    return load(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--packmol", type=Path)
    parser.add_argument(
        "--dp", nargs="+", type=int, choices=(100, 500), default=[100, 500]
    )
    parser.add_argument("--kinds", nargs="+", choices=KINDS, default=list(KINDS))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--packmol-timeout", type=float, default=600)
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker, load(args.worker.parent / "manifest.json"))
        return
    if (
        args.output is None
        or args.packmol is None
        or args.jobs < 1
        or not math.isfinite(args.packmol_timeout)
        or args.packmol_timeout <= 0
    ):
        parser.error("Provide --output, --packmol and positive job count and timeout")
    packmol = args.packmol.resolve()
    if not packmol.is_file() or not os.access(packmol, os.X_OK):
        parser.error("--packmol must be an executable file")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    binding = provenance()
    manifest = {
        "schema": "island.j158.packing_panel.v1",
        "source_files": {
            **binding["source_files"],
            "scripts/validate_j158.py": digest(Path(__file__)),
        },
        "packages": binding["packages"],
        "packmol": {"path": str(packmol), "sha256": digest(packmol)},
        "packing": {
            "max_attempts": 4,
            "packmol_timeout_seconds": args.packmol_timeout,
            "vdw_scale": 0.6,
            "max_reported_contacts": 100,
        },
        "cases": [c for c in cases(set(args.dp)) if c["kind"] in args.kinds],
        "assignment": "unmeasured",
        "ring_threading": "unmeasured",
    }
    with (output / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        path = output / "manifest.json"
        if path.exists() and load(path) != manifest:
            raise ValueError("Campaign inputs, executable, or source differ")
        write_json(path, manifest)
        rows = {}
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [
                pool.submit(run_case, output, case, manifest)
                for case in manifest["cases"]
            ]
            for future in as_completed(futures):
                row = future.result()
                rows[row["id"]] = row
                print(row["id"], row["status"], row.get("category", ""), flush=True)
                write_json(output / "results.json", [rows[k] for k in sorted(rows)])
        if {
            **source_inventory(ROOT),
            "scripts/validate_j158.py": digest(Path(__file__)),
        } != manifest["source_files"] or digest(packmol) != manifest["packmol"][
            "sha256"
        ]:
            raise ValueError("Campaign source or executable changed during execution")
        write_json(
            output / "receipt.json",
            {
                "cases": len(rows),
                "passed": sum(r["status"] == "passed" for r in rows.values()),
                "manifest_sha256": digest(path),
                "results_sha256": digest(output / "results.json"),
                "source_verified_after_run": True,
                "python": sys.version,
                "controller_jobs": args.jobs,
            },
        )


if __name__ == "__main__":
    main()
