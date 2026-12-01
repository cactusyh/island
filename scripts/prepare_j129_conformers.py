"""Prepare low-clash rigid and relaxed-coordinate controls for the frozen CF3 fit."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    jobs = []
    for name, smiles in [
        ("diaryl", "FC(F)(F)C(c1ccccc1)(c1ccccc1)C(F)(F)F"),
        ("tolyl", "FC(F)(F)C(c1ccc(C)cc1)C(F)(F)F"),
    ]:
        path = (5, 4, 1, 0)
        original = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if AllChem.EmbedMolecule(
            original, randomSeed=713
        ) or AllChem.MMFFOptimizeMolecule(original, maxIters=2000):
            raise ValueError("Initialization failed")
        for angle in (0, 20, 40, 60):
            mol = Chem.Mol(original)
            rdMolTransforms.SetDihedralDeg(mol.GetConformer(), *path, angle)
            ff = AllChem.MMFFGetMoleculeForceField(
                mol, AllChem.MMFFGetMoleculeProperties(mol)
            )
            ff.MMFFAddTorsionConstraint(*path, False, angle, angle, 200.0)
            if (
                ff.Minimize(maxIts=3000)
                or abs(
                    rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *path) - angle
                )
                > 0.08
            ):
                raise ValueError("MMFF preparation failed")
            geometry = out / f"{name}-{angle}.mol"
            Chem.MolToMolFile(mol, str(geometry))
            jobs.append(
                {
                    "name": name,
                    "smiles": smiles,
                    "torsion": path,
                    "angle_deg": angle,
                    "method": "b3lyp-d3bj/def2-svp",
                    "calculation": "prepared_single_point",
                    "reference_geometry": {
                        "path": str(geometry),
                        "sha256": sha256(geometry.read_bytes()).hexdigest(),
                    },
                }
            )
    (out / "manifest.json").write_text(json.dumps(jobs, indent=2) + "\n")


if __name__ == "__main__":
    main()
