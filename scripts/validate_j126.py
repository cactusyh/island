"""Evaluate final-graph imide forces, explicit planar terms and periodic recipe."""

import argparse
import json
import os
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from island.epoxy.chemistry import monomer
from island.forcefields.emc_graph import _section
from island.forcefields.emc_profiles import install
from island.forcefields.opls_imide import PROFILE
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check


def planar_energy(directory):
    data = (directory / "system.data").read_text()
    atoms = [r.split() for r in _section(data, "Atoms").splitlines()]
    conf = Chem.Conformer(len(atoms))
    for row in atoms:
        conf.SetAtomPosition(int(row[0]) - 1, list(map(float, row[4:7])))
    values = []
    for row in _section(data, "Impropers").splitlines():
        _, kind, *sites = map(int, row.split())
        angle = rdMolTransforms.GetDihedralRad(conf, *(i - 1 for i in sites))
        values.append({1: 1.0, 2: 10.5}[kind] * (1 - np.cos(2 * angle)))
    expected = sum(values)
    actual = np.loadtxt(directory / "energies.txt")[3]
    if len(values) != 3 or expected < 1e-5 or abs(expected - actual) > 1e-8:
        raise ValueError(f"Incorrect LAMMPS imide planarity energy: {values}, {actual}")
    return {
        "analytic_kcal_mol": expected,
        "lammps_kcal_mol": actual,
        "terms_kcal_mol": values,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=False)
    field = out / "field"
    install(PROFILE, field)
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    checks = {}
    for name, smiles in [
        ("alkyl", "CCN1C(=O)CCC1=O"),
        ("aryl", "O=C1N(c2ccccc2)C(=O)c2ccccc21"),
    ]:
        mol = monomer(smiles, 173)
        nitrogen = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
        checks[name] = numerical_check(
            mol,
            "opls",
            field,
            out / name,
            lmp,
            gradient_site=nitrogen,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        )
        checks[name]["planarity"] = planar_energy(out / name / "reference")
    recipe = json.loads(Path("examples/validation/imide_smoke_j126.json").read_text())
    for name, repeat in [
        ("aryl", recipe["components"][0]["polymer"]["repeat_units"]["A"]),
        ("alkyl", "*CC(N1C(=O)CCC1=O)*"),
    ]:
        recipe["components"][0]["polymer"]["repeat_units"]["A"] = repeat
        options = {"lammps": lmp, "packmol": os.environ["ISLAND_PACKMOL"]}
        result = run_recipe(recipe, out / ("md-" + name), **options)
        if (
            result["status"] != "completed"
            or run_recipe(recipe, out / ("md-" + name), **options) != result
        ):
            raise ValueError("MD/resume failed")
        checks[name]["md"] = {
            "recipe_psmiles": repeat,
            "resume_identical": True,
            "result": result,
        }
    (out / "checks.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    main()
