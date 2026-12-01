"""Compare complete graph panels without hiding losses or changed inputs."""

import argparse
import gzip
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path


def read(path):
    results = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            row = json.loads(line)
            key = row["panel"], row["id"], row["field"]
            if key in results or row["mode"] != "graph":
                raise ValueError("Unique complete-graph results required")
            results[key] = row
    expected = {
        (p, f): n
        for p, n in [("fixed982", 982), ("challenge", 34)]
        for f in ("pcff", "opls")
    }
    if Counter((p, f) for p, _, f in results) != expected:
        raise ValueError("Complete 982+34 two-field panel required")
    return results


def compare(before, after):
    old, new = read(before), read(after)
    if old.keys() != new.keys():
        raise ValueError("Case identities changed")
    groups, changes = {}, []
    for key in sorted(old):
        a, b = old[key], new[key]
        for attr in (
            "psmiles",
            "smiles",
            "dp",
            "end_groups",
            "seed",
            "backend_timeout",
        ):
            if a.get(attr) != b.get(attr):
                raise ValueError(f"Input/protocol changed: {key}, {attr}")
        group = groups.setdefault(
            f"{key[0]}:{key[2]}",
            {"attempted": 0, "before": 0, "after": 0, "gained": [], "lost": []},
        )
        group["attempted"] += 1
        group["before"] += bool(a["strict"])
        group["after"] += bool(b["strict"])
        if a["strict"] != b["strict"]:
            label = "gained" if b["strict"] else "lost"
            group[label].append(key[1])
            changes.append(
                {
                    "panel": key[0],
                    "id": key[1],
                    "field": key[2],
                    "change": label,
                    "before_failure": a.get("failure"),
                    "after_failure": b.get("failure"),
                }
            )
    return {
        "groups": groups,
        "changes": changes,
        "input_sha256": {
            str(p): sha256(p.read_bytes()).hexdigest() for p in (before, after)
        },
        "md": "unmeasured",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "out"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.out.write_text(
        json.dumps(compare(a.before, a.after), indent=2, allow_nan=False) + "\n"
    )
