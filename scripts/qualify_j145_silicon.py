"""HMDS size/time replication; property agreement requires adequate sampling."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from scripts.measure_j142_silicon import run
from scripts.validate_j128_liquid import SEEDS

SIZES = (24, 48)
TARGETS = {"density": (0.7584, 0.05), "hvap_kJ_mol": (37.4, 0.10)}


def summarize(root):
    groups = []
    for family in ("pcff", "opls"):
        for size in SIZES:
            records = [
                json.loads(
                    (
                        root / f"{family}-{size}" / f"hmds-298-{s}" / "result.json"
                    ).read_text()
                )
                for s in SEEDS
            ]
            if any(
                r["molecules"] != size or r["seed"] != s or r["temperature_K"] != 298
                for s, r in zip(SEEDS, records, strict=True)
            ):
                raise ValueError("Replica identity differs from campaign")
            if any(
                r["field_sha256"] != records[0]["field_sha256"]
                or r["protocol"] != records[0]["protocol"]
                for r in records
            ):
                raise ValueError("Replicas use different parameters or protocols")
            row = {
                "field": family,
                "molecules": size,
                "seeds": list(SEEDS),
                "protocol": records[0]["protocol"],
                "field_sha256": records[0]["field_sha256"],
            }
            for metric, (target, tolerance) in TARGETS.items():
                values = np.array([r[metric]["mean"] for r in records])
                if not np.isfinite(values).all():
                    raise ValueError("Nonfinite replica estimates")
                mean = float(values.mean())
                sampled = all(r[metric]["status"] == "ok" for r in records)
                row[metric] = {
                    "mean": mean,
                    "replica_means": values.tolist(),
                    "replica_standard_error": float(
                        values.std(ddof=1) / np.sqrt(len(values))
                    ),
                    "sampling_passed": sampled,
                    "reference": target,
                    "relative_error": (mean - target) / target,
                    "qualified": sampled and abs(mean - target) / target <= tolerance,
                }
            groups.append(row)
    for row in groups:
        other = next(
            r
            for r in groups
            if r["field"] == row["field"] and r["molecules"] != row["molecules"]
        )
        for metric in TARGETS:
            delta = (
                abs(row[metric]["mean"] - other[metric]["mean"]) / TARGETS[metric][0]
            )
            row[metric]["size_relative_difference"] = delta
            row[metric]["qualified"] &= (
                other[metric]["sampling_passed"] and delta <= 0.02
            )
    return {
        "groups": groups,
        "size_difference_tolerance": 0.02,
        "reference": "10.1021/acsphyschemau.1c00014, SI S22/S38",
        "scope": "HMDS only; does not qualify Si-O-C, vinyl or reaction products",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--production-steps", type=int, default=200000)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--summarize", action="store_true")
    a = p.parse_args()
    if not a.summarize:
        if a.workers < 1:
            p.error("workers must be positive")
        a.out.mkdir(parents=True, exist_ok=False)
        with ThreadPoolExecutor(a.workers) as pool:
            jobs = []
            for family in ("pcff", "opls"):
                for size in SIZES:
                    dest = a.out / f"{family}-{size}"
                    dest.mkdir()
                    jobs.extend(
                        pool.submit(
                            run,
                            dest,
                            family,
                            "hmds",
                            298,
                            seed,
                            molecules=size,
                            production_steps=a.production_steps,
                            nvt_steps=10000,
                            npt_steps=40000,
                        )
                        for seed in SEEDS
                    )
            for job in jobs:
                job.result()
    (a.out / "summary.json").write_text(
        json.dumps(summarize(a.out), indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
