"""Join complete EMC and RadonPy panels and rank reported missing interactions."""

import argparse
import gzip
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from island.forcefields.chemical_gaps import reported_terms


def read(path):
    with gzip.open(path, "rt") as handle:
        return [json.loads(line) for line in handle]


def summarize(emc, gaff):
    groups = {}
    inputs = {}
    missing = defaultdict(set)
    for path, field_key, passed_key in (
        (emc, "field", "strict"),
        (gaff, "family", "island_assigned"),
    ):
        rows = read(path)
        seen = set()
        for row in rows:
            key = row["panel"], row["id"], row[field_key]
            if key in seen:
                raise ValueError(f"Duplicate benchmark result {key}")
            seen.add(key)
            spec = {k: row[k] for k in ("smiles", "psmiles", "polymer") if k in row}
            if len(spec) != 1:
                raise ValueError("Exactly one chemical input per result required")
            if "psmiles" in spec:
                spec.update(
                    dp=row.get("dp", 4), end_groups=row.get("end_groups", [None, None])
                )
            identity = row["panel"], row["id"]
            if inputs.setdefault(identity, spec) != spec:
                raise ValueError(f"Chemical inputs differ between fields: {identity}")
            name = f"{row['panel']}:{row[field_key]}"
            group = groups.setdefault(
                name,
                {
                    "attempted": 0,
                    "assigned": 0,
                    "native_matches": 0 if field_key == "family" else None,
                },
            )
            group["attempted"] += 1
            group["assigned"] += bool(row[passed_key])
            if group["native_matches"] is not None:
                group["native_matches"] += bool(row.get("parameter_match"))
            failure = row.get("failure", {})
            for term in reported_terms(failure.get("diagnostic", "")):
                types = tuple(term["types"])
                # FRC bond increments are directed. Preserve their source orientation.
                if term["kind"] in ("bond", "angle", "torsion"):
                    types = min(types, types[::-1])
                missing[row[field_key], term["kind"], types].add(
                    (row["panel"], row["id"])
                )
    expected = {
        f"{panel}:{ff}": n
        for panel, n in (("fixed982", 982), ("challenge", 34))
        for ff in ("gaff", "gaff2", "pcff", "opls")
    }
    if {k: v["attempted"] for k, v in groups.items()} != expected:
        raise ValueError("Four-field complete 982+34 panel required")
    return {
        "groups": groups,
        "input_sha256": {
            str(p): sha256(p.read_bytes()).hexdigest() for p in (emc, gaff)
        },
        "missing_terms": [
            {
                "field": f,
                "kind": k,
                "types": list(t),
                "cases": sorted(c),
                "count": len(c),
            }
            for (f, k, t), c in sorted(
                missing.items(), key=lambda pair: (-len(pair[1]), pair[0])
            )
        ],
        "md": "unmeasured",
        "charge_method_gaff": "gasteiger",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("emc", type=Path)
    p.add_argument("gaff", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.write_text(
        json.dumps(summarize(a.emc, a.gaff), indent=2, allow_nan=False) + "\n"
    )
