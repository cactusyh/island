"""Same-code v3 controls for every coverage or atom-type-count change in v4."""

import argparse
import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from rdkit import rdBase

from island.forcefields.emc_profiles import install
from scripts.benchmark_final_graphs import execute, write


def read(path):
    with gzip.open(path, "rt") as handle:
        rows = [r for r in map(json.loads, handle) if r["field"] == "opls"]
    indexed = {(r["panel"], r["id"]): r for r in rows}
    if len(rows) != len(indexed) or len(rows) != 1016:
        raise ValueError("Expected 1016 unique OPLS complete-graph records")
    if any(r["mode"] != "graph" for r in rows):
        raise ValueError("Controls require complete-graph records")
    return indexed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument(
        "--baseline",
        type=Path,
        default=Path("docs/evidence/phase_4j111/results.jsonl.gz"),
    )
    args = parser.parse_args()
    old, new = read(args.baseline), read(args.new)
    if old.keys() != new.keys():
        raise ValueError("Baseline and new panel differ")
    for key in old:
        for name in ("psmiles", "smiles", "end_groups", "dp", "seed"):
            if old[key].get(name) != new[key].get(name):
                raise ValueError(f"Input changed: {key}, {name}")
    selected = [
        key
        for key in sorted(new)
        if (
            old[key]["assigned"] != new[key]["assigned"]
            or (
                old[key]["assigned"]
                and new[key]["assigned"]
                and old[key].get("type_counts") != new[key].get("type_counts")
            )
        )
    ]
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "v3"
    install("opls-polymer-v3", field)
    jobs = []
    for key in selected:
        row = new[key]
        job = {
            name: row[name]
            for name in (
                "id",
                "panel",
                "field",
                "mode",
                "dp",
                "seed",
                "backend_timeout",
                "psmiles",
                "smiles",
                "end_groups",
            )
            if name in row
        }
        job["field_dir"] = str(field.resolve())
        jobs.append(job)
    root = args.out / "cases"
    root.mkdir()
    with ThreadPoolExecutor(args.workers) as pool:
        controls = list(pool.map(lambda job: execute(job, root, 180), jobs))
    rows = []
    for key, control in zip(selected, controls, strict=True):
        rows.append(
            {
                "panel": key[0],
                "id": key[1],
                "historical_assigned": old[key]["assigned"],
                "current_v3_assigned": control["assigned"],
                "current_v4_assigned": new[key]["assigned"],
                "profile_gain": new[key]["assigned"] and not control["assigned"],
                "profile_loss": not new[key]["assigned"] and control["assigned"],
                "current_v3_type_counts": control.get("type_counts"),
                "current_v4_type_counts": new[key].get("type_counts"),
                "historical_type_counts": old[key].get("type_counts"),
                "control": control,
                "new_failure": new[key].get("failure"),
            }
        )
    write(
        args.out / "controls.json",
        {
            "rdkit_version": rdBase.rdkitVersion,
            "selected_records": len(rows),
            "profile_gains": sum(r["profile_gain"] for r in rows),
            "profile_losses": sum(r["profile_loss"] for r in rows),
            "records": rows,
        },
    )
    print(len(rows), "controls", flush=True)


if __name__ == "__main__":
    main()
