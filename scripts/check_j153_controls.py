"""Check native assignment/force/short-MD independently of typing-only audits."""

import argparse
import json
import os
from pathlib import Path

from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from scripts.audit_j153_phosphorus import CASES
from scripts.benchmark_silicon import probe


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    result = []
    selected = (
        "trimethylphosphine",
        "triphenylphosphine",
        "phosphazene",
        "tetramethylphosphonium",
        "ether-control",
        "acetate-control",
        "trimethyl-phosphate",
        "triphenylphosphine-oxide",
        "dimethyl-phosphate-anion",
    )
    for profile in ("pcff-benzyl-ester-research-v1", "pcff-phosphate-typing-v1"):
        field = args.out / profile
        install(profile, field)
        hashes = _field_sources("pcff", None, field)[3]
        for name in selected:
            row = probe(
                {"case": name, "input": CASES[name], "set": "j153-controls"},
                "pcff",
                field,
                args.out / (profile + "-" + name),
                os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                hashes,
            )
            row["profile"] = profile
            result.append(row)
            (args.out / "results.json").write_text(
                json.dumps(result, indent=2, allow_nan=False) + "\n"
            )
            print(profile, name, row["assignment"], row["md"], flush=True)


if __name__ == "__main__":
    main()
