"""Compare complete panels and rerun changed v9 cases at the same 30 s timeout."""

import argparse
import json
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from island.forcefields.emc_profiles import install
from scripts.benchmark_final_graphs import execute, write
from scripts.validate_j122_controls import index

INPUT_KEYS = (
    "id",
    "panel",
    "psmiles",
    "smiles",
    "end_groups",
    "dp",
    "seed",
    "field",
    "mode",
)


def compare(old, new):
    if old.keys() != new.keys():
        raise ValueError("Panel identities changed")
    changes = []
    for key in sorted(old):
        a, b = old[key], new[key]
        if any(a.get(k) != b.get(k) for k in INPUT_KEYS):
            raise ValueError(f"Chemical input changed: {key}")
        if a["assigned"] != b["assigned"] or (
            b["assigned"] and a.get("type_counts") != b.get("type_counts")
        ):
            changes.append(key)
    return changes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("v10", type=Path)
    parser.add_argument("research", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with tarfile.open("docs/evidence/phase_4j122/panel.tar.gz") as archive:
        old = index(archive.extractfile("results.jsonl.gz").read())
    panels = {
        "v10": index(args.v10.read_bytes()),
        "research": index(args.research.read_bytes()),
    }
    changes = {name: compare(old, panel) for name, panel in panels.items()}
    keys = sorted(set().union(*changes.values()))
    args.out.mkdir(parents=True, exist_ok=False)
    field, cases = args.out / "v9", args.out / "cases"
    install("opls-polymer-v9", field)
    cases.mkdir()
    jobs = [
        {
            **{n: old[k][n] for n in INPUT_KEYS if n in old[k]},
            "backend_timeout": 30,
            "field_dir": str(field.resolve()),
        }
        for k in keys
    ]
    with ThreadPoolExecutor(4) as pool:
        controls = list(pool.map(lambda job: execute(job, cases, 150), jobs))
    baseline = {(r["panel"], r["id"]): r for r in controls}
    results = {
        "schema": 1,
        "qualification": "Assignment/type-count changes only; no physical validation",
        "backend_timeout_seconds": 30,
        "changed_cases": [],
        "groups": {},
    }
    for name, panel in panels.items():
        for group in ("fixed982", "challenge"):
            selected = [k for k in old if k[0] == group]
            gains = [
                k[1]
                for k in selected
                if panel[k]["assigned"] and not baseline.get(k, old[k])["assigned"]
            ]
            losses = [
                k[1]
                for k in selected
                if not panel[k]["assigned"] and baseline.get(k, old[k])["assigned"]
            ]
            results["groups"][name + ":" + group] = {
                "attempted": len(selected),
                "assigned": sum(panel[k]["assigned"] for k in selected),
                "gains": sorted(gains),
                "losses": sorted(losses),
            }
    for key in keys:
        results["changed_cases"].append(
            {
                "id": key[1],
                "panel": key[0],
                "historical_v9": old[key],
                "control_v9": baseline[key],
                **{name: panel[key] for name, panel in panels.items()},
            }
        )
    write(args.out / "comparison.json", results)
    print(json.dumps(results["groups"], indent=2))


if __name__ == "__main__":
    main()
