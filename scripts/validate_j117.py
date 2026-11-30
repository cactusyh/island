"""Numerical and short periodic-MD checks for the source-bound OPLS v8 profile."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc_profiles import install
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check

NUMERICAL = [
    ("succinimide", "O=C1CCC(=O)N1"),
    ("methylsuccinimide", "CC1CC(=O)NC1=O"),
]
POLYMERS = [
    (
        "NH-imide-linked-chain",
        "homopolymer",
        {"repeat_units": {"A": "*CC1C(CC*)C(=O)NC1=O"}, "dp": 2},
    ),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--case",
        action="append",
        choices=[row[0] for row in NUMERICAL + POLYMERS],
        help="Run selected cases only; default runs every case",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install("opls-polymer-v8", field)
    records = []

    def save():
        (args.out / "checks.json").write_text(json.dumps(records, indent=2) + "\n")

    for name, smiles in NUMERICAL:
        if args.case and name not in args.case:
            continue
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
    for name, architecture, polymer in POLYMERS:
        if args.case and name not in args.case:
            continue
        recipe = {
            "schema": 2,
            "components": [
                {
                    "name": name,
                    "count": 2,
                    "architecture": architecture,
                    "polymer": {**polymer, "end_groups": [None, None]},
                }
            ],
            "forcefield": {"name": "opls", "profile": "opls-polymer-v8"},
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
