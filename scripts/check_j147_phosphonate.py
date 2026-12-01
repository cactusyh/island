"""Evaluate source-anion and separated salt energy gradients and permutations."""

import argparse
import json
import os
from pathlib import Path

from scripts.benchmark_silicon import molecule
from scripts.validate_j107 import numerical_check


def check(field, out):
    out.mkdir(parents=True, exist_ok=False)
    results = []
    for name, smiles in [("anion", "COP(=O)([O-])C"), ("salt", "COP(=O)([O-])C.[Na+]")]:
        mol = molecule({"input": smiles})
        results.append(
            {
                "case": name,
                **numerical_check(
                    mol,
                    "opls",
                    field,
                    out / name,
                    os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                    ewald_accuracy=1e-10,
                    coulomb_table=False,
                    gradient_site=2,
                ),
            }
        )
        (out / "result.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("field", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    check(a.field, a.out)
