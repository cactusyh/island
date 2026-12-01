"""Produce four MMFF-constrained input geometries for independent Psi4 single points."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    out = p.parse_args().out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    jobs = json.loads(Path(__file__).with_name("relaxed-propyl.json").read_text())
    for request in jobs:
        mol = Chem.AddHs(Chem.MolFromSmiles(request["smiles"]))
        opts = AllChem.ETKDGv3()
        opts.randomSeed = 2026
        if AllChem.EmbedMolecule(mol, opts) or AllChem.MMFFOptimizeMolecule(
            mol, maxIters=2000
        ):
            raise ValueError("Initial conformer failed")
        path = request["torsion"]
        angle = request["angle_deg"]
        rdMolTransforms.SetDihedralDeg(mol.GetConformer(), *path, angle)
        force = AllChem.MMFFGetMoleculeForceField(
            mol, AllChem.MMFFGetMoleculeProperties(mol)
        )
        force.MMFFAddTorsionConstraint(*path, False, angle, angle, 200)
        if (
            force.Minimize(maxIts=3000)
            or abs(rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *path) - angle)
            > 0.1
        ):
            raise ValueError("Constrained conformer failed")
        f = out / f"propyl-{angle}.mol"
        Chem.MolToMolFile(mol, str(f))
        request.update(
            name="propyl-prepared",
            calculation="prepared_single_point",
            reference_geometry={
                "path": str(f),
                "sha256": sha256(f.read_bytes()).hexdigest(),
            },
        )
    (out / "manifest.json").write_text(json.dumps(jobs, indent=2) + "\n")


if __name__ == "__main__":
    main()
