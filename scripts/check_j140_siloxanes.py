"""Check coupled bend/torsion energies, 1-4 conventions and native gradients."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.assignment import assign_emc_graph
from scripts.compare_j117_qm import compare
from scripts.validate_j107 import numerical_check


def check(qm, field, out):
    out.mkdir(parents=True, exist_ok=False)
    compare(qm, out, field, json.loads((field / "profile.json").read_text()))
    comparison = json.loads((out / "comparison.json").read_text())
    if len(comparison["groups"]) != 2 or any(
        not r["complete"] or r["expected_points"] != 9 for r in comparison["groups"]
    ):
        raise ValueError("Both complete angle/torsion surfaces required")
    controls = []
    for group in comparison["groups"]:
        mol = monomer(group["smiles"], 541)
        a = assign_emc_graph(mol, "opls", field_dir=field)
        controls.append(
            dict(
                model=group["name"],
                conventions=[
                    s
                    for s in a.parameters.splitlines()
                    if s.split()[:1] in (["special_bonds"], ["pair_modify"])
                ],
                **numerical_check(
                    mol,
                    "opls",
                    field,
                    out / group["name"],
                    os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                    gradient_site=1,
                    ewald_accuracy=1e-10,
                    coulomb_table=False,
                ),
            )
        )
    (out / "controls.json").write_text(json.dumps(controls, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for a in ("qm", "field", "out"):
        p.add_argument(a, type=Path)
    a = p.parse_args()
    check(a.qm, a.field, a.out)
