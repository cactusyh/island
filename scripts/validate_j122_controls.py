"""Same-code, same-timeout v8/v9 controls for changed historical panel outcomes."""

import argparse
import gzip
import json
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from island.forcefields.emc_profiles import install
from scripts.benchmark_final_graphs import execute, write


def index(payload):
    rows = [json.loads(s) for s in gzip.decompress(payload).splitlines()]
    if len(rows) != 1016 or any(
        r["field"] != "opls" or r["mode"] != "graph" for r in rows
    ):
        raise ValueError("Require 1016 OPLS complete graph outcomes")
    result = {(r["panel"], r["id"]): r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Duplicate panel IDs")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with tarfile.open("docs/evidence/phase_4j117/panel.tar.gz") as archive:
        old = index(archive.extractfile("results.jsonl.gz").read())
    new = index(args.new.read_bytes())
    if old.keys() != new.keys():
        raise ValueError("Panel identities changed")
    for key in old:
        for name in ("psmiles", "smiles", "end_groups", "dp", "seed", "field", "mode"):
            if old[key].get(name) != new[key].get(name):
                raise ValueError(f"Chemical input changed: {key}, {name}")
    changed = [
        key
        for key in sorted(old)
        if old[key]["assigned"] != new[key]["assigned"]
        or (
            new[key]["assigned"]
            and old[key].get("type_counts") != new[key].get("type_counts")
        )
    ]
    args.out.mkdir(parents=True, exist_ok=False)
    jobs = []
    for version in ("v8", "v9"):
        field = args.out / version
        install("opls-polymer-" + version, field)
        for key in changed:
            r = new[key]
            job = {
                k: r[k]
                for k in (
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
                if k in r
            }
            jobs.append(
                (
                    version,
                    {**job, "backend_timeout": 30, "field_dir": str(field.resolve())},
                )
            )
        (args.out / (version + "-cases")).mkdir()

    def run(pair):
        version, job = pair
        return version, execute(job, args.out / (version + "-cases"), 120)

    with ThreadPoolExecutor(4) as pool:
        controls = list(pool.map(run, jobs))
    by_key = {}
    for version, r in controls:
        by_key.setdefault((r["panel"], r["id"]), {})[version] = r
    records = [
        {
            "panel": k[0],
            "id": k[1],
            "historical_assigned": old[k]["assigned"],
            "primary_v9_assigned": new[k]["assigned"],
            "controls": by_key[k],
            "profile_gain": by_key[k]["v9"]["assigned"]
            and not by_key[k]["v8"]["assigned"],
            "profile_loss": by_key[k]["v8"]["assigned"]
            and not by_key[k]["v9"]["assigned"],
        }
        for k in changed
    ]
    result = {
        "input_identity_verified": True,
        "historical_backend_timeouts": sorted(
            {r["backend_timeout"] for r in old.values()}
        ),
        "primary_backend_timeouts": sorted(
            {r["backend_timeout"] for r in new.values()}
        ),
        "control_backend_timeout": 30,
        "changed_records": len(changed),
        "profile_gains": sum(r["profile_gain"] for r in records),
        "profile_losses": sum(r["profile_loss"] for r in records),
        "records": records,
    }
    write(args.out / "controls.json", result)
    print(json.dumps({k: v for k, v in result.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()
