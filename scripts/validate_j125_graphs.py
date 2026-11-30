"""Replay all ten J124 gains plus explicit nitrile architecture/boundary probes."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

from island.forcefields.emc_profiles import install
from island.forcefields.opls_nitrile_fit import PROFILE
from scripts.audit_opls_chemical_gaps import probe_jobs
from scripts.benchmark_final_graphs import execute, write
from scripts.validate_j123_controls import INPUT_KEYS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install(PROFILE, field)
    controls = Path("docs/evidence/phase_4j124/paired-controls.json")
    historical = json.loads(controls.read_text())["changed_cases"]
    jobs = [
        {
            **{k: r["v2"][k] for k in INPUT_KEYS if k in r["v2"]},
            "field_dir": str(field.resolve()),
            "backend_timeout": 30,
        }
        for r in historical
    ]
    if len(jobs) != 10 or any(not r["v2"]["assigned"] for r in historical):
        raise ValueError("Unexpected J124 gain set")
    manifest = Path("examples/validation/nitrile_graphs_j125.json")
    probes = json.loads(manifest.read_text())
    jobs += probe_jobs(probes, field, 30)
    expected = {r["id"]: r["role"] != "boundary" for r in probes["cases"]}
    expected.update({r["id"]: True for r in historical})
    cases = args.out / "cases"
    cases.mkdir()
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(lambda j: execute(j, cases, 150), jobs))
    correct = [r["assigned"] == expected[r["id"]] for r in rows]
    result = {
        "schema": 1,
        "all_expected_outcomes": all(correct),
        "outcomes": rows,
        "expected": expected,
        "inputs": {
            str(p): sha256(p.read_bytes()).hexdigest() for p in (controls, manifest)
        },
        "qualification": "Ten historical gains and explicit architecture/boundary probes only; not a new 982-case survey or independent property validation",
    }
    write(args.out / "results.json", result)
    print(
        json.dumps(
            {
                "attempted": len(rows),
                "assigned": sum(r["assigned"] for r in rows),
                "expected_outcomes": sum(correct),
            },
            indent=2,
        )
    )
    if not all(correct):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
