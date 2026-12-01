"""Restricted OPLS experiment for neutral saturated-acyl 2,2,2-trifluoroethyl esters."""

import argparse
import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from island.forcefields.emc_profiles import _install_extension
from island.forcefields.opls_fluoro_bridge import fluorine_parameters
from scripts.benchmark_final_graphs import run_case
from scripts.validate_j123_controls import INPUT_KEYS

PROFILE = "opls-trifluoroethyl-ester-v1"
PARENT = "opls-para-bromo-aryl-ether-v1"
KIND = "f1tfe"
V3 = 0.2434073


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1 or "(?" not in text:
        raise ValueError("Unexpected OPLS rules")
    pattern = "F(C(F)(F)(C(H)(H)(O(C(=O)(C(~*)(~*)(~*))))))"
    rule = f"17100\t{KIND}\tF\t-\t-\t0\t{pattern}\n"
    return text.replace("(?", "(?\n  (" + KIND + ")", 1).replace(marker, rule + marker)


def parameters(text):
    return fluorine_parameters(
        text, KIND, "J134 linear fluoroalkyl ester F", f"o2 c4 c4 {KIND} {V3} 3 0"
    )


EDITS = {"top": typing, "prm": parameters}
EVIDENCE = {
    "target": "saturated-carbon-C(=O)-O-CH2-CF3 only",
    "V3_kcal_mol": V3,
    "physical_validation": "gas-phase research only",
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out.resolve() / "field"
    _install_extension(sys.modules[__name__], field, None)
    with gzip.open("docs/evidence/phase_4j132/gaps.json.gz", "rt") as f:
        ids = json.load(f)["panels"]["fixed982"]["families"][
            "fluorinated_ester_junction"
        ]["ids"]
    with gzip.open("docs/evidence/phase_4j133/results.jsonl.gz", "rt") as f:
        jobs = [
            {
                **{k: r[k] for k in INPUT_KEYS if k in r},
                "field_dir": str(field),
                "backend_timeout": 30,
            }
            for r in map(json.loads, f)
            if r["panel"] == "fixed982" and r["id"] in ids
        ]
    if len(jobs) != len(ids):
        raise ValueError("Incomplete candidate set")
    with (
        ProcessPoolExecutor(args.workers) as pool,
        gzip.open(args.out / "twelve.jsonl.gz", "wt") as f,
    ):
        for r in pool.map(run_case, jobs):
            f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main()
