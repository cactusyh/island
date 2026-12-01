"""Replay every J126 fixed-panel failure which reports the saturated C / ether O increment."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

from scripts.benchmark_final_graphs import run_case
from scripts.validate_j123_controls import INPUT_KEYS


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("field", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    base = Path("docs/evidence/phase_4j126/full-panel")
    jobs = []
    for name, expected in json.loads((base / "summary.json").read_text())[
        "result_files_sha256"
    ].items():
        raw = (base / name).read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise ValueError("Changed baseline")
        for r in map(json.loads, gzip.decompress(raw).splitlines()):
            if r["panel"] == "fixed982" and any(
                "{c4, o2e}" in term or "{o2e, c4}" in term
                for term in r.get("failure", {}).get("parameter_tuples", [])
            ):
                jobs.append(
                    {
                        **{k: r[k] for k in INPUT_KEYS if k in r},
                        "field_dir": str(args.field.resolve()),
                        "backend_timeout": 30,
                    }
                )
    if len(jobs) != 20:
        raise ValueError("Incomplete panel")
    with ProcessPoolExecutor(args.workers) as pool, gzip.open(args.output, "xt") as out:
        for r in pool.map(run_case, jobs):
            out.write(
                json.dumps(
                    {
                        k: r.get(k)
                        for k in ("id", "panel", "psmiles", "assigned", "failure")
                    }
                )
                + "\n"
            )


if __name__ == "__main__":
    main()
