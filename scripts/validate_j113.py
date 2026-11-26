"""Numerical and short periodic-MD checks for the source-bound OPLS v4 profile."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc_profiles import install
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check

NUMERICAL = [
    ("nitroalkane", "CCC(C)[N+](=O)[O-]"),
    ("nitroaryl", "CCc1ccc([N+](=O)[O-])cc1"),
    ("n-aryl-amide", "CCC(=O)N(C)c1ccc(C)cc1"),
    ("cyclic-ether", "CCC1CCOCC1"),
    ("aryl-sulfone", "Cc1ccccc1S(=O)(=O)c1ccccc1CC"),
    ("branched-alkene", "CCC(C)=CCCO"),
]
POLYMERS = [
    ("nitroalkyl", "*CC([N+](=O)[O-])*"),
    ("nitrostyrene", "*CC(c1ccc([N+](=O)[O-])cc1)*"),
    ("n-aryl-amide", "*CC(c1ccc(N(C)C(C)=O)cc1)*"),
    ("cyclic-ether", "*CC(C1CCOCC1)*"),
    ("aryl-sulfone", "*c1ccc(S(=O)(=O)c2ccc(*)cc2C)cc1C"),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install("opls-polymer-v4", field)
    records = []

    def save():
        (args.out / "checks.json").write_text(json.dumps(records, indent=2) + "\n")

    for name, smiles in NUMERICAL:
        row = {"kind": "numerical", "name": name, "smiles": smiles}
        try:
            row.update(
                numerical_check(
                    monomer(smiles, 173),
                    "opls",
                    field,
                    args.out / name,
                    os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                    ewald_accuracy=1e-10,
                    coulomb_table=False,
                )
            )
            row["passed"] = True
        except Exception as exc:  # noqa: BLE001 - retain every failed check
            row.update(passed=False, error=str(exc))
        records.append(row)
        save()
        print(name, row["passed"], flush=True)
    for name, repeat in POLYMERS:
        recipe = {
            "schema": 2,
            "components": [
                {
                    "name": name,
                    "count": 2,
                    "polymer": {
                        "repeat_units": {"A": repeat},
                        "dp": 3,
                        "end_groups": [None, None],
                    },
                }
            ],
            "forcefield": {"name": "opls", "profile": "opls-polymer-v4"},
            "density_g_cm3": 0.3,
            "seed": 173,
            "md": {
                "nvt_steps": 100,
                "npt_steps": 100,
                "production_steps": 100,
                "sample_every": 10,
                "segment_steps": 100,
            },
        }
        row = {"kind": "periodic_md", "name": name, "recipe": recipe}
        destination = args.out / ("md-" + name)
        try:
            result = run_recipe(
                recipe,
                destination,
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
            resumed = run_recipe(
                recipe,
                destination,
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
            row.update(
                passed=result["status"] == "completed" and resumed == result,
                resume_identical=resumed == result,
                result=result,
            )
        except Exception as exc:  # noqa: BLE001 - retain every failed recipe
            row.update(passed=False, error=str(exc))
        records.append(row)
        save()
        print(name, row["passed"], flush=True)
    if not all(row["passed"] for row in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
