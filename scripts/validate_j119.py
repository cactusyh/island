"""Native whole-graph/fragment energy parity and polymer recipe integration."""

import argparse
import json
import os
from dataclasses import asdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from island.epoxy.chemistry import monomer
from island.epoxy.validation import evaluate
from island.forcefields._emc_graph_input import graph_input
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.workflows.recipe import run_recipe
from scripts.validate_j116 import POLYMERS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", help="Run a single named validation case")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install("opls-polymer-v8", field)
    lammps = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    records = []

    def save(row):
        records.append(row)
        (args.out / "checks.json").write_text(json.dumps(records, indent=2) + "\n")
        print(row["name"], row["passed"], flush=True)

    for name, smiles in [
        ("long-alkane", "C" * 28),
        ("brominated-branch", "C" * 13 + "C(c1ccc(Br)cc1)" + "C" * 13),
        ("finite-bicyclic-network", "CCCCCC1CCC2CCCC(C1)C2CCCCCC"),
        (
            "epoxy-amine-tertiary-product",
            "CC(C)(c1ccc(OCC(O)CN(CC(O)COc2ccc(C(C)(C)c3ccc(OCC4CO4)cc3)cc2)C2CCC(CC3CCC(N)CC3)CC2)cc1)c1ccc(OCC2CO2)cc1",
        ),
    ]:
        if args.case and args.case != name:
            continue
        row = {"name": name, "smiles": smiles, "kind": "numerical"}
        try:
            try:
                mol = monomer(smiles, 173)
                row["embedding"] = "default"
            except ValueError:
                source = graph_input(Chem.MolFromSmiles(smiles), 173)
                mol = source.mol
                conf = Chem.Conformer(mol.GetNumAtoms())
                for i, pos in enumerate(source.xyz):
                    conf.SetAtomPosition(i, pos)
                mol.RemoveAllConformers()
                mol.AddConformer(conf)
                AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
                row["embedding"] = "shared_graph_ETKDG_fallback"
            # Perturb coordinates so energy agreement tests non-equilibrium forces.
            conf = mol.GetConformer()
            xyz = conf.GetPositions() + np.random.default_rng(173).normal(
                0, 0.03, (mol.GetNumAtoms(), 3)
            )
            for i, pos in enumerate(xyz):
                conf.SetAtomPosition(i, pos)
            whole = assign_polymer_parameters(mol, "opls", field_dir=field)
            path = args.out / name
            path.mkdir()
            (path / "whole.json").write_text(json.dumps(asdict(whole), indent=2))
            _, _, forces, energies = evaluate(
                path / "whole",
                whole.data,
                whole.parameters,
                lammps,
                direct_ewald=True,
                ewald_accuracy=1e-10,
                coulomb_table=False,
            )
            comparisons = []
            for radius in (11, 13):
                fragment = assign_polymer_parameters(
                    mol,
                    "opls",
                    backend="opls-fragments",
                    field_dir=field,
                    directory=path / f"radius-{radius}",
                    radius=radius,
                )
                _, _, actual_f, actual_e = evaluate(
                    path / f"eval-{radius}",
                    fragment.data,
                    fragment.parameters,
                    lammps,
                    direct_ewald=True,
                    ewald_accuracy=1e-10,
                    coulomb_table=False,
                )
                de = float(np.max(np.abs(energies - actual_e)))
                native_order = [
                    whole.site_to_atom_id[i] - 1 for i in range(mol.GetNumAtoms())
                ]
                fragment_order = [
                    fragment.site_to_atom_id[i] - 1 for i in range(mol.GetNumAtoms())
                ]
                df = float(
                    np.max(np.abs(forces[native_order] - actual_f[fragment_order]))
                )
                comparisons.append(
                    {
                        "radius": radius,
                        "maximum_component_energy_error": de,
                        "maximum_force_error": df,
                        "native_calls": fragment.provenance["native_backend_calls"],
                        "fragments": len(fragment.provenance["fragments"]),
                    }
                )
                if de > 1e-7 or df > 1e-7:
                    raise ValueError(f"Fragment energy/force mismatch: {de}, {df}")
            row.update(passed=True, comparisons=comparisons)
        except Exception as exc:  # noqa: BLE001 -- retain actual failed native evidence
            row.update(passed=False, error=str(exc))
        save(row)
    for name, architecture, polymer in POLYMERS:
        if args.case and args.case != name:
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
            "forcefield": {
                "name": "opls",
                "profile": "opls-polymer-v8",
                "backend": "fragments",
            },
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
        row = {"name": name, "kind": "periodic_md", "recipe": recipe}
        try:
            destination = args.out / ("md-" + name)
            result = run_recipe(
                recipe, destination, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"]
            )
            resumed = run_recipe(
                recipe, destination, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"]
            )
            row.update(
                passed=result["status"] == "completed" and result == resumed,
                resume_identical=result == resumed,
                result=result,
            )
        except Exception as exc:  # noqa: BLE001
            row.update(passed=False, error=str(exc))
        save(row)
    if not records or not all(r["passed"] for r in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
