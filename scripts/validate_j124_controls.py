"""Paired v1 controls for every changed outcome on the complete J124 panel."""

import argparse
import json
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from island.forcefields.emc_profiles import install
from scripts.benchmark_final_graphs import execute, write
from scripts.validate_j122_controls import index
from scripts.validate_j123_controls import INPUT_KEYS, compare


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    with tarfile.open("docs/evidence/phase_4j123/panel-research.tar.gz") as archive:
        old = index(archive.extractfile("results.jsonl.gz").read())
    new = index(args.new.read_bytes())
    changed = compare(old, new)
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "v1"
    cases = args.out / "cases"
    cases.mkdir()
    install("opls-junction-research-v1", field)
    jobs = [
        {
            **{n: old[k][n] for n in INPUT_KEYS if n in old[k]},
            "backend_timeout": 30,
            "field_dir": str(field.resolve()),
        }
        for k in changed
    ]
    with ThreadPoolExecutor(4) as pool:
        controls = list(pool.map(lambda j: execute(j, cases, 150), jobs))
    baseline = {(r["panel"], r["id"]): r for r in controls}
    groups = {}
    for panel in ("fixed982", "challenge"):
        keys = [k for k in old if k[0] == panel]
        groups[panel] = {
            "attempted": len(keys),
            "old_assigned": sum(old[k]["assigned"] for k in keys),
            "new_assigned": sum(new[k]["assigned"] for k in keys),
            "gains": [
                k[1]
                for k in keys
                if new[k]["assigned"] and not baseline.get(k, old[k])["assigned"]
            ],
            "losses": [
                k[1]
                for k in keys
                if not new[k]["assigned"] and baseline.get(k, old[k])["assigned"]
            ],
        }
    result = {
        "schema": 1,
        "backend_timeout_seconds": 30,
        "groups": groups,
        "changed_cases": [
            {
                "id": k[1],
                "panel": k[0],
                "historical_v1": old[k],
                "control_v1": baseline[k],
                "v2": new[k],
            }
            for k in changed
        ],
    }
    write(args.out / "comparison.json", result)
    print(json.dumps(groups, indent=2))


if __name__ == "__main__":
    main()
