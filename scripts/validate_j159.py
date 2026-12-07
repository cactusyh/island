"""Run the fixed DP100 staged compression panel through the public recipe."""

import argparse
import itertools
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from island.workflows.recipe import digest, run_recipe, write_json
from scripts.validate_j157 import provenance, recipe, source_inventory


def load(path):
    return json.loads(path.read_text())


def protocol(kind, seed):
    raw = recipe(kind, 100, seed)
    raw.update(chains=2, density_g_cm3=0.15, packing={"packmol_timeout_seconds": None})
    raw["compression"] = {
        "density_targets_g_cm3": [0.20, 0.25, 0.30, 0.36, 0.42, 0.48, 0.54, 0.60],
        "steps_per_stage": 5000,
    }
    raw["md"] = {
        "timestep_fs": 0.25,
        "nvt_steps": 2000,
        "npt_steps": 4000,
        "sample_every": 250,
        "segment_steps": 2000,
    }
    return raw


def trial(root, engines, kind, seed):
    case = f"{kind}-dp100-s{seed}"
    out = root / case
    out.mkdir()
    log = root / f"{case}.json"
    raw = protocol(kind, seed)
    record = {"case": case, "kind": kind, "seed": seed, "status": "failed"}
    started = time.monotonic()
    try:
        paused = run_recipe(raw, out, stop_after="compression", **engines)
        if paused != {"status": "paused", "stage": "compression-0001"}:
            raise ValueError(f"Unexpected compression pause: {paused}")
        previous = out / "compression-0001/checkpoint.json"
        saved = digest(previous)
        final = run_recipe(raw, out, stop_after="npt", **engines)
        if final != {"status": "paused", "stage": "npt"} or digest(previous) != saved:
            raise ValueError("NPT continuation did not preserve the first checkpoint")
        record.update(status="passed", first_checkpoint_reused=True)
    except Exception as exc:  # noqa: BLE001 - retain failure denominators
        state = out / "status.json"
        record.update(
            error_type=type(exc).__name__,
            diagnostic=str(exc),
            workflow=load(state) if state.exists() else None,
        )
    record["compressed_stages"] = [
        {
            "native": load(p / "result.json"),
            "geometry": load(p / "periodic-geometry.json"),
        }
        for p in sorted(out.glob("compression-*"))
        if (p / "checkpoint.json").is_file()
    ]
    if (out / "npt/checkpoint.json").is_file():
        record["npt"] = load(out / "npt/result.json")
    record["seconds"] = time.monotonic() - started
    write_json(log, record)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lammps", type=Path, required=True)
    parser.add_argument("--packmol", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    root = args.output.resolve()
    engines = {"lammps": args.lammps.resolve(), "packmol": args.packmol.resolve()}
    root.mkdir(parents=True, exist_ok=False)
    cases = list(itertools.product(("PE", "PEG", "block"), (2026, 2027)))
    binding = provenance()
    source_root = Path(binding["source_root"])
    driver = Path(__file__).resolve()
    driver_sha = digest(driver)
    native = {k: {"path": str(p), "sha256": digest(p)} for k, p in engines.items()}
    manifest = {
        "cases": [
            {"kind": kind, "seed": seed, "recipe": protocol(kind, seed)}
            for kind, seed in cases
        ],
        "engines": native,
        "driver_sha256": driver_sha,
        "provenance": binding,
        "jobs": args.jobs,
    }
    write_json(root / "manifest.json", manifest)
    rows = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for pending in as_completed(
            [pool.submit(trial, root, engines, *case) for case in cases]
        ):
            row = pending.result()
            rows.append(row)
            print(row["case"], row["status"], row.get("diagnostic", ""), flush=True)
            write_json(
                root / "results.json", sorted(rows, key=lambda item: item["case"])
            )
    if (
        source_inventory(source_root) != binding["source_files"]
        or digest(driver) != driver_sha
        or any(digest(path) != native[k]["sha256"] for k, path in engines.items())
    ):
        raise ValueError("Panel code or engines changed during execution")
    write_json(
        root / "receipt.json",
        {
            "cases": len(rows),
            "passed": sum(row["status"] == "passed" for row in rows),
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
            "source_verified_after_run": True,
        },
    )


if __name__ == "__main__":
    main()
