"""Verify and compare the J126/J129/J131 full OPLS panels on identical inputs."""

import argparse
import gzip
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from scripts.validate_j123_controls import INPUT_KEYS


def read_rows(files):
    rows = {}
    for path in files:
        with gzip.open(path, "rt") as stream:
            for r in map(json.loads, stream):
                key = (r["panel"], r["id"])
                if key in rows:
                    raise ValueError(f"Duplicate panel/input {key}")
                rows[key] = r
    if Counter(k[0] for k in rows) != {"fixed982": 982, "challenge": 34}:
        raise ValueError("Panel denominator changed")
    return rows


def compare(base, rows, hashes):
    if base.keys() != rows.keys():
        raise ValueError("Panel identities differ")
    summary = {}
    for panel in ("fixed982", "challenge"):
        changed = []
        types = Counter()
        incomplete = Counter()
        passed = 0
        for k, r in rows.items():
            if k[0] != panel:
                continue
            if any(r.get(key) != base[k].get(key) for key in INPUT_KEYS):
                raise ValueError(f"Input changed: {k}")
            if r["assigned"] != r["strict"]:
                raise ValueError(f"Non-strict result: {k}")
            if r["assigned"]:
                if r["field_sha256"] != hashes:
                    raise ValueError("Unexpected successful assignment field")
                passed += 1
                types.update(r["type_counts"].keys())
            else:
                incomplete.update(set(r.get("failure", {}).get("parameter_tuples", [])))
            if r["strict"] != base[k]["strict"]:
                changed.append(
                    {"id": r["id"], "from": base[k]["strict"], "to": r["strict"]}
                )
        summary[panel] = {
            "attempted": sum(k[0] == panel for k in rows),
            "strict": passed,
            "changes": sorted(changed, key=lambda r: r["id"]),
            "observed_types_by_number_of_assigned_graphs": dict(
                sorted(types.items(), key=lambda item: (-item[1], item[0]))
            ),
            "missing_tuples_by_number_of_failed_graphs": dict(
                sorted(incomplete.items(), key=lambda item: (-item[1], item[0]))
            ),
        }
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--evidence", type=Path, default=Path("docs/evidence"))
    a = p.parse_args()
    base = a.evidence / "phase_4j126/full-panel"
    pins = json.loads((base / "summary.json").read_text())["result_files_sha256"]
    for name, expected in pins.items():
        if sha256((base / name).read_bytes()).hexdigest() != expected:
            raise ValueError("Changed J126 baseline")
    ref = read_rows([base / name for name in pins])
    datasets = {}
    fingerprints = {}
    for stage in ("j129", "j131"):
        directory = a.evidence / f"phase_4{stage}"
        raw = directory / "panel/results.jsonl.gz"
        sets = read_rows([raw])
        hashes = json.loads((directory / "profile.json").read_text())["installed"]
        fingerprints[stage] = sha256(raw.read_bytes()).hexdigest()
        datasets[stage] = (sets, hashes)
    j129, h129 = datasets["j129"]
    j131, h131 = datasets["j131"]
    summary = {
        "raw_sha256": fingerprints,
        "J129_vs_J126": compare(ref, j129, h129),
        "J131_vs_J126": compare(ref, j131, h131),
        "J131_vs_J129": compare(j129, j131, h131),
    }
    a.output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
