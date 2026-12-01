"""Rank J131 diagnostics by input and distinct capped graph on each frozen panel."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from island.forcefields.chemical_gaps import digest, reported_terms
from scripts.summarize_j131_release import read_rows
from scripts.validate_j123_controls import INPUT_KEYS

# Preserve backend tuple orientation. Group known reverse reports explicitly.
FAMILIES = {
    "aryl_bromide": {"site cc(Br)c"},
    "fluorinated_ester_junction": {
        "torsion o2s:c3oe:c4:f1",
        "torsion c3oe:c4:c4:f1",
        "torsion o2s:c4oe:c4:f1",
    },
    "aromatic_nitrogen_fragment": {"site ccc(nc)c(c)n"},
    "carbonyl_hydroxyl_increment": {
        "charge_increment c3oe:o2h",
        "charge_increment o2h:c3oe",
    },
    "terminal_arylamide_torsion": {"torsion c3a:n3am1:c3oam:h1co"},
}


def observations(failure):
    context = {
        s["site_id"]: s for s in failure.get("polymer_context", {}).get("sites", [])
    }
    sites = []
    labels = set()
    categories = set(failure["categories"])
    explained = set()
    for env in failure["environments"]:
        site = env["site_id"]
        sites.append(
            {
                **context.get(site, {"site_id": site, "roles": []}),
                "fragment": env["fragment"],
                "element": env["element"],
            }
        )
        labels.add("site " + env["fragment"])
    if {s["site_id"] for s in sites} != set(failure["source_sites"]):
        raise ValueError("Reported sites and localized environments disagree")
    if sites:
        explained.add("atom_typing")
    for term in reported_terms(failure["diagnostic"]):
        labels.add(term["kind"] + " " + ":".join(term["types"]))
        explained.add(term["kind"])
    labels.update("category " + kind for kind in categories - explained)
    return sorted(labels), sites


def rank(cases, selected):
    hits = [k for k, c in cases.items() if selected.intersection(c["observations"])]
    only = [k for k in hits if set(cases[k]["observations"]) <= selected]
    cooccurs = Counter(
        obs for k in hits for obs in cases[k]["observations"] if obs not in selected
    )
    return {
        "ids": hits,
        "distinct_graphs": len({cases[k]["graph"] for k in hits}),
        "only_reported_ids": only,
        "cooccurring_inputs": dict(sorted(cooccurs.items())),
    }


def audit(evidence):
    src = evidence / "phase_4j131"
    raw = src / "panel/results.jsonl.gz"
    fingerprints = json.loads((src / "coverage.json").read_text())["raw_sha256"]
    if sha256(raw.read_bytes()).hexdigest() != fingerprints["j131"]:
        raise ValueError("J131 panel has changed")
    identity_path = evidence / "phase_4j122/final-gap-matrix.json.gz"
    with gzip.open(identity_path, "rt") as file:
        identities = {(r["panel"], r["id"]): r for r in json.load(file)["records"]}
    rows = read_rows([raw])
    if rows.keys() != identities.keys():
        raise ValueError("Graph identity panel differs")
    panels = defaultdict(dict)
    for key, row in sorted(rows.items()):
        identity = identities[key]
        spec = {k: row[k] for k in INPUT_KEYS if k not in ("id", "panel") and k in row}
        if (
            spec != identity["input"]
            or digest(identity["canonical_smiles"]) != identity["chemical_graph_sha256"]
        ):
            raise ValueError(f"Changed graph identity: {key}")
        if row["strict"] != row["assigned"]:
            raise ValueError(f"Unexpected assignment mode: {key}")
        case = {"graph": identity["chemical_graph_sha256"], "strict": row["strict"]}
        if row["strict"]:
            case.update(observations=[], sites=[], categories=[])
        else:
            failure = row["failure"]
            labels, sites = observations(failure)
            case.update(
                observations=labels,
                sites=sites,
                categories=sorted(failure["categories"]),
            )
        panels[key[0]][key[1]] = case
    results = {}
    for name, cases in panels.items():
        labels = {obs for c in cases.values() for obs in c["observations"]}
        counts = Counter(
            "+".join(c["categories"]) for c in cases.values() if not c["strict"]
        )
        results[name] = {
            "attempted": len(cases),
            "strict": sum(c["strict"] for c in cases.values()),
            "distinct_graphs": len({c["graph"] for c in cases.values()}),
            "failure_combinations": dict(sorted(counts.items())),
            "families": {k: rank(cases, group) for k, group in FAMILIES.items()},
            "observations": {k: rank(cases, {k}) for k in sorted(labels)},
            "cases": cases,
        }
    return {
        "j131_rows_sha256": fingerprints["j131"],
        "graph_identity_archive_sha256": sha256(identity_path.read_bytes()).hexdigest(),
        "panels": results,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--evidence", type=Path, default=Path("docs/evidence"))
    a = p.parse_args()
    raw = json.dumps(audit(a.evidence), sort_keys=True, separators=(",", ":")).encode()
    a.output.write_bytes(gzip.compress(raw, mtime=0))


if __name__ == "__main__":
    main()
