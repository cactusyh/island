"""Permutation and finite-difference force checks on reconstructed carbamates."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc import _field_sources
from scripts.validate_j107 import numerical_check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    manifest = json.loads((args.field / "profile.json").read_text())
    hashes = _field_sources("opls/2024/opls-aa", None, args.field)[3]
    if manifest["profile"] != "opls-tertiary-carbamate-research-v1" or any(
        manifest["installed"][k] != v for k, v in hashes.items()
    ):
        raise ValueError("Unmodified tertiary-carbamate research profile required")
    args.out.mkdir(parents=True, exist_ok=False)
    rows = []
    for name, smiles in (
        ("dimethyl", "COC(=O)N(C)C"),
        ("diethyl", "COC(=O)N(CC)CC"),
        ("isopropyl", "COC(=O)N(C)C(C)C"),
    ):
        mol = monomer(smiles, 2026)
        nitrogen = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
        row = numerical_check(
            mol,
            "opls",
            args.field,
            args.out / name,
            os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            ewald_accuracy=1e-10,
            coulomb_table=False,
            gradient_site=nitrogen,
        )
        row.update(case=name, smiles=smiles)
        rows.append(row)
        (args.out / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
        print(name, "passed", flush=True)


if __name__ == "__main__":
    main()
