"""Pair the 261 J125 imide failures with J126 on the same capped DP4 graphs."""

import argparse
import gzip
import json
import tarfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

from scripts.benchmark_final_graphs import run_case
from scripts.validate_j123_controls import INPUT_KEYS


def summarize(subset, results, labels_path, installed):
    with gzip.open(labels_path) as handle:
        labels = {
            r["id"]: r for r in json.load(handle)["records"] if r["panel"] == "fixed982"
        }
    with gzip.open(results) as handle:
        rows = [json.loads(line) for line in handle]
    classes = ("N_aryl", "N_alkyl", "N_other")
    groups = {name: {"attempted": 0, "assigned": 0} for name in classes}
    categories = Counter()
    successes = []
    for old, row in zip(subset, rows, strict=True):
        if any(old.get(k) != row.get(k) for k in INPUT_KEYS):
            raise ValueError("Paired graph inputs changed")
        label = labels[row["id"]]
        for name in classes:
            if "imide:" + name in label["labels"]:
                groups[name]["attempted"] += 1
                groups[name]["assigned"] += row["assigned"]
        if row["assigned"]:
            if not row["strict"] or row["field_sha256"] != installed:
                raise ValueError("Field or stereo qualification changed")
            counts = row["type_counts"]
            motif_counts = Counter(
                m["imide_substitution"]
                for m in label["motifs"]
                if m["motif"] == "imide"
            )
            for name, suffix in [("N_aryl", "a"), ("N_alkyl", "m")]:
                actual = sum(
                    counts.get("ni" + scaffold + suffix, 0) for scaffold in "spd"
                )
                if actual != motif_counts[name]:
                    raise ValueError(
                        f"Historical {name} sites disagree for {row['id']}"
                    )
            successes.append(row["id"])
        else:
            categories.update(row["failure"]["categories"])
    return {
        "attempted": len(rows),
        "historical_assigned": 0,
        "assigned": len(successes),
        "field_sha256": installed,
        "subtypes": groups,
        "assigned_ids": successes,
        "reported_failure_categories_overlapping": categories,
        "raw_results_sha256": sha256(results.read_bytes()).hexdigest(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--summarize-only", action="store_true")
    args = parser.parse_args()
    evidence = Path("docs/evidence")
    previous = json.loads((evidence / "phase_4j125/imide-remaining.json").read_text())
    with tarfile.open(evidence / "phase_4j124/panel.tar.gz") as archive:
        raw = archive.extractfile("results.jsonl.gz").read()
    if sha256(raw).hexdigest() != previous["J124_results_sha256"]:
        raise ValueError("Historical panel digest changed")
    ids = set(previous["input_ids"])
    subset = [
        r
        for line in gzip.decompress(raw).splitlines()
        if (r := json.loads(line))["panel"] == "fixed982" and r["id"] in ids
    ]
    if (
        len(subset) != 261
        or {r["id"] for r in subset} != ids
        or any(r["assigned"] for r in subset)
    ):
        raise ValueError("Changed historical imide panel")
    labels = evidence / "phase_4j122/final-gap-matrix.json.gz"
    manifest = json.loads((args.field / "profile.json").read_text())
    if manifest["profile"] != "opls-imide-research-v1":
        raise ValueError("J126 profile required")
    if args.summarize_only:
        print(
            json.dumps(
                summarize(subset, args.out, labels, manifest["installed"]), indent=2
            )
        )
        return
    jobs = [
        {
            **{k: r[k] for k in INPUT_KEYS if k in r},
            "backend_timeout": 30,
            "field_dir": str(args.field.resolve()),
        }
        for r in subset
    ]
    with (
        args.out.open("xb") as f,
        gzip.GzipFile(fileobj=f, mode="wb") as gz,
        ProcessPoolExecutor(args.workers) as pool,
    ):
        for row in pool.map(run_case, jobs):
            gz.write((json.dumps(row, allow_nan=False) + "\n").encode())


if __name__ == "__main__":
    main()
