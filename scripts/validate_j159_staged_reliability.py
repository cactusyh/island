"""Resumable DP100 packing panel with isolated cases and resource observations."""

import argparse
import fcntl
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import psutil

from island.workflows.recipe import digest, run_recipe, write_json
from island.workflows.recipe_staged_packing import load
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import provenance, source_inventory


def recipes():
    panel = {}
    for material in ("PE", "PEG", "block"):
        for chains in (6, 18):
            for seed in (2026, 2027):
                polymer = {
                    "repeat_units": {"A": "*CC*" if material == "PE" else "*CCO*"},
                    "dp": 100,
                }
                if material == "block":
                    polymer = {
                        "repeat_units": {"A": "*CC*", "B": "*CCO*"},
                        "blocks": [["A", 50], ["B", 50]],
                    }
                panel[f"{material}-dp100-n{chains}-s{seed}"] = {
                    "architecture": "block" if material == "block" else "homopolymer",
                    "polymer": polymer,
                    "chains": chains,
                    "seed": seed,
                    "density_g_cm3": 0.15,
                    "forcefield": {"name": "gaff2", "charge": "gasteiger"},
                    "conformation": {"method": "graph_templates"},
                    "packing": {
                        "strategy": "staged",
                        "batch_chains": 3,
                        "max_attempts": 2,
                        "max_rollbacks": 2,
                        "rollback_batches": 1,
                        "loops_per_batch": 100,
                        "boundary_margin_A": 0.2,
                        "packmol_timeout_seconds": None,
                    },
                }
    return panel


def packing_metrics(run):
    state = run / "packing-state"
    records = []
    for path in sorted((state / "attempts").glob("attempt-*/checkpoint.json")):
        verify_files(path.parent, load(path))
        records.append(
            {
                "directory": path.parent.name,
                **load(path.parent / "attempt.json"),
                **load(path.parent / "result.json"),
            }
        )
    progress = (
        load(state / "progress.json") if (state / "progress.json").exists() else {}
    )
    active = {r["directory"] for r in progress.get("active", [])}
    # Initial conformers are counted once, never again when copied into an attempt.
    initial = [load(p) for p in (state / "inputs").glob("chain-*/record.json")]
    rebuilt = [
        load(p)
        for r in records
        if r["rebuild_conformers"]
        for p in (state / "attempts" / r["directory"]).glob("chain-*/record.json")
    ]
    phases = Counter()
    for r in records:
        phases.update(r.get("phase_seconds", {}))
    return {
        "attempts": len(records),
        "accepted_attempts": sum(r["status"] == "accepted" for r in records),
        "active_batches": len(active),
        "rollbacks": len(progress.get("rollbacks", [])),
        "failure_categories": dict(
            Counter(r["category"] for r in records if r["status"] != "accepted")
        ),
        "initial_conformers": len(initial),
        "completed_rebuilt_conformers": len(rebuilt),
        "initial_build_seconds": sum(r["build_seconds"] for r in initial),
        "rebuilt_build_seconds": sum(r["build_seconds"] for r in rebuilt),
        "phase_seconds": dict(phases),
        "unmeasured_attempts": [
            r["directory"] for r in records if "phase_seconds" not in r
        ],
        "rolled_back_accepted_seconds": sum(
            r["seconds"]
            for r in records
            if r["status"] == "accepted" and r["directory"] not in active
        ),
        "failure_seconds": sum(
            r["seconds"] for r in records if r["status"] != "accepted"
        ),
        "case_storage_bytes": sum(
            p.stat().st_size for p in run.rglob("*") if p.is_file()
        ),
    }


def worker(root, case):
    manifest = load(root / "manifest.json")
    raw = manifest["recipes"][case]
    engines = {k: v["path"] for k, v in manifest["engines"].items()}
    run = root / "run" / case
    row = {"case": case, "chains": raw["chains"], "seed": raw["seed"], "dp": 100}
    start = time.monotonic()
    try:
        run_recipe(raw, run, stop_after="packing", **engines)
        report = load(run / "packing/periodic-geometry.json")
        stats = load(run / "packing/packing-statistics.json")
        before = digest(run / "packing/checkpoint.json")
        packing_seconds = time.monotonic() - start
        replay_start = time.monotonic()
        run_recipe(raw, run, stop_after="packing", **engines)
        if digest(run / "packing/checkpoint.json") != before:
            raise ValueError("Replay changed final packing checkpoint")
        row.update(
            status="passed",
            atoms=stats["atoms"],
            geometry=report["status"],
            density_g_cm3=report["density_g_cm3"],
            rigid_placement_max_error_A=report["rigid_placement_max_error_A"],
            packing_checkpoint_sha256=before,
            replay=True,
            packing_seconds=packing_seconds,
            replay_seconds=time.monotonic() - replay_start,
        )
    except Exception as exc:  # noqa: BLE001 - preserve scientific failures in the denominator
        row.update(status="failed", error_type=type(exc).__name__, error=str(exc))
    row.update(seconds=time.monotonic() - start, metrics=packing_metrics(run))
    write_json(run / "benchmark-result.json", row)


def inventory(root):
    return {
        p.relative_to(root).as_posix(): digest(p)
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def verify_case(root, case):
    receipt = load(root / f"case-receipt-{case}.json")
    run = root / "run" / case
    if {p.relative_to(run).as_posix() for p in run.rglob("*") if p.is_file()} != set(
        receipt["files"]
    ):
        raise ValueError("Case file inventory changed")
    verify_files(run, receipt["files"])
    verify_files(root, receipt["observations"])
    row = load(run / "benchmark-result.json")
    if row["case"] != case:
        raise ValueError("Case result identity changed")
    return {**row, "peak_process_tree_rss_mib": receipt["peak_process_tree_rss_mib"]}


def execute(root, case):
    # Each invocation gets its own log, including resumes after interruption.
    number = len(list(root.glob(f"resources-{case}-*.jsonl")))
    resources = root / f"resources-{case}-{number:03d}.jsonl"
    log = root / f"worker-{case}-{number:03d}.log"
    start, peak = time.monotonic(), 0.0
    with log.open("w") as stream, resources.open("x") as samples:
        process = subprocess.Popen(
            [
                sys.executable,
                str(Path(__file__).resolve()),
                str(root),
                "--worker",
                case,
            ],
            stdout=stream,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        try:
            observed = psutil.Process(process.pid)
            while process.poll() is None:
                rss = 0
                try:
                    processes = [observed, *observed.children(recursive=True)]
                except psutil.NoSuchProcess:
                    processes = []
                for child in processes:
                    try:
                        rss += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                peak = max(peak, rss / 1024**2)
                samples.write(
                    json.dumps(
                        {"seconds": time.monotonic() - start, "rss_mib": rss / 1024**2}
                    )
                    + "\n"
                )
                samples.flush()
                time.sleep(0.25)
        except KeyboardInterrupt:
            if process.poll() is None:
                os.killpg(process.pid, signal.SIGINT)
                process.wait()
            raise
    if process.returncode:
        raise RuntimeError(
            f"Worker interrupted/crashed ({process.returncode}); rerun the same campaign: {log}"
        )
    run = root / "run" / case
    write_json(
        root / f"case-receipt-{case}.json",
        {
            "files": inventory(run),
            "observations": {p.name: digest(p) for p in (resources, log)},
            "peak_process_tree_rss_mib": peak,
        },
    )
    return verify_case(root, case)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packmol")
    parser.add_argument("--lammps")
    parser.add_argument("--worker", choices=list(recipes()))
    args = parser.parse_args()
    root = args.output.resolve()
    if args.worker:
        worker(root, args.worker)
        return
    if not args.packmol or not args.lammps:
        parser.error("--packmol and --lammps are required for the campaign")
    engines = {}
    for k in ("packmol", "lammps"):
        found = shutil.which(getattr(args, k))
        if found is None:
            raise FileNotFoundError(getattr(args, k))
        path = Path(found).resolve()
        engines[k] = {"path": str(path), "sha256": digest(path)}
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".campaign.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        campaign(root, engines)


def campaign(root, engines):
    driver = Path(__file__).resolve()
    helpers = {"scripts/archive_j157.py": digest(driver.parent / "archive_j157.py")}
    if (root / "manifest.json").exists():
        manifest = load(root / "manifest.json")
        if (
            manifest["recipes"] != recipes()
            or manifest["engines"] != engines
            or manifest["driver_sha256"] != digest(driver)
            or manifest["helper_sha256"] != helpers
        ):
            raise ValueError("Campaign settings/driver differ from frozen manifest")
        verify_files(driver.parents[1], manifest["provenance"]["source_files"])
    else:
        if any(p.name != ".campaign.lock" for p in root.iterdir()):
            raise FileExistsError("New campaign requires an empty output directory")
        manifest = {
            "provenance": provenance(),
            "driver_path": "scripts/validate_j159_staged_reliability.py",
            "driver_sha256": digest(driver),
            "helper_sha256": helpers,
            "engines": engines,
            "recipes": recipes(),
            "cases": list(recipes()),
            "scope": "DP100, 6/18 chains, PE/PEG/block, seeds 2026/2027; packing only",
        }
        write_json(root / "manifest.json", manifest)
    rows = []
    for case in manifest["cases"]:
        row = (
            verify_case(root, case)
            if (root / f"case-receipt-{case}.json").exists()
            else execute(root, case)
        )
        rows.append(row)
        write_json(root / "results.json", rows)
        print(
            case,
            row["status"],
            round(row["seconds"], 2),
            row["metrics"]["failure_categories"],
            flush=True,
        )
    verified = (
        source_inventory(driver.parents[1]) == manifest["provenance"]["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and all(digest(driver.parents[1] / p) == v for p, v in helpers.items())
        and all(digest(Path(e["path"])) == e["sha256"] for e in engines.values())
    )
    write_json(
        root / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
        },
    )
    if not verified or any(r["status"] != "passed" for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
