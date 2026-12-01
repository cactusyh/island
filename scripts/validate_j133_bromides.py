"""Exercise the narrowly substituted aryl-Br model via native assignment and recipes."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.opls_bromo_aryl_ether import PROFILE
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check

REPEAT = "*C(C*)c1c(ccc(c1)Br)OC"
CASES = [
    ("para", "COc1ccc(Br)cc1", True),
    ("alkyl-isomer", "CCOc1cc(C)c(Br)cc1", True),
    ("ortho", "COc1ccccc1Br", False),
    ("meta", "COc1cc(Br)ccc1", False),
    ("phenol", "Oc1ccc(Br)cc1", False),
    ("acetoxy", "CC(=O)Oc1ccc(Br)cc1", False),
    ("di-bromo", "COc1ccc(Br)c(Br)c1", False),
    ("mixed-halo", "COc1ccc(Br)c(F)c1", False),
    ("aryl-ketone", "CC(=O)c1ccc(Br)cc1", False),
    ("fused", "COc1ccc2cc(Br)ccc2c1", False),
    ("PI136-model", "CCc1ccc(Br)cc1", True),
]
POLYMERS = {
    "dp2": ("homopolymer", {"repeat_units": {"A": REPEAT}, "dp": 2}),
    "dp4": ("homopolymer", {"repeat_units": {"A": REPEAT}, "dp": 4}),
    "block": (
        "block",
        {"repeat_units": {"A": REPEAT, "B": "*CC*"}, "blocks": [["A", 2], ["B", 2]]},
    ),
    "branch": (
        "branched",
        {
            "repeat_units": {"A": "*CC*"},
            "dp": 4,
            "branches": [{"anchor_site": 4, "psmiles": "*CCc1c(OC)ccc(Br)c1"}],
        },
    ),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("field", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    records = []
    for name, smiles, expected in CASES:
        mol = monomer(smiles, 173)
        row = {"name": name, "smiles": smiles, "expected": expected}
        try:
            assign_emc_graph(mol, "opls", field_dir=a.field)
            row["assigned"] = True
        except ForceFieldError as exc:
            row.update(assigned=False, diagnostic=str(exc)[-1000:])
        if row["assigned"] and name == "alkyl-isomer":
            row["numerical"] = numerical_check(
                mol,
                "opls",
                a.field,
                a.out / name,
                os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                ewald_accuracy=1e-10,
                coulomb_table=False,
            )
        records.append(row)
        (a.out / "controls.json").write_text(json.dumps(records, indent=2) + "\n")
    for name, (kind, polymer) in POLYMERS.items():
        recipe = {
            "schema": 2,
            "components": [
                {
                    "name": name,
                    "count": 2,
                    "architecture": kind,
                    "polymer": {**polymer, "end_groups": [None, None]},
                }
            ],
            "forcefield": {"name": "opls", "profile": PROFILE},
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
        result = run_recipe(
            recipe,
            a.out / name,
            lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            packmol=os.environ["ISLAND_PACKMOL"],
        )
        if result["status"] != "completed":
            raise ValueError(f"{name}: {result['status']}")
    if any(r["assigned"] != r["expected"] for r in records):
        raise ValueError("Domain control mismatch")


if __name__ == "__main__":
    main()
