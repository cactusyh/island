"""Prepare independent gas-phase S-C-C-O scans of epoxy/thiol product fragments."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

# Secondary alcohol, alkyl thioether, adjacent alkyl/aryl ether.
MODELS = {
    "train": ("CSC[C@H](O)COC", (1, 2, 3, 4)),
    "phenoxy": ("CCSC[C@H](O)COc1ccccc1", (2, 3, 4, 5)),
    "ester": ("COC(=O)CCSC[C@H](O)COC", (6, 7, 8, 9)),
    "adduct": ("COC(=O)CCSC[C@H](O)COc1ccccc1", (6, 7, 8, 9)),
    "ethoxy": ("CCSC[C@@H](O)COCC", (2, 3, 4, 5)),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--confirmation",
        action="store_true",
        help="Generate only independent combined-adduct and ethoxy models",
    )
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    single, relaxed = [], []
    for name, (smiles, path) in MODELS.items():
        if (name in ("adduct", "ethoxy")) != args.confirmation:
            continue
        seeds = (173, 719) if name == "train" else (719,)
        for seed in (541,) if args.confirmation else seeds:
            mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
            if [mol.GetAtomWithIdx(i).GetSymbol() for i in path] != [
                "S",
                "C",
                "C",
                "O",
            ]:
                raise ValueError("Unexpected scanned torsion")
            if AllChem.EmbedMolecule(
                mol, randomSeed=seed
            ) or AllChem.MMFFOptimizeMolecule(mol, maxIters=2000):
                raise ValueError("Could not initialize conformer")
            angles = (
                range(-135, 181, 45)
                if args.confirmation
                else range(-150, 181, 30 if (name, seed) == ("train", 173) else 60)
            )
            for angle in angles:
                point = Chem.Mol(mol)
                rdMolTransforms.SetDihedralDeg(point.GetConformer(), *path, angle)
                ff = AllChem.MMFFGetMoleculeForceField(
                    point, AllChem.MMFFGetMoleculeProperties(point)
                )
                ff.MMFFAddTorsionConstraint(*path, False, angle, angle, 1000.0)
                if ff.Minimize(maxIts=3000):
                    raise ValueError("Constrained MMFF preparation failed")
                file = out / f"{name}-{seed}-{angle}.mol"
                Chem.MolToMolFile(point, str(file))
                geom = {
                    "path": str(file),
                    "sha256": sha256(file.read_bytes()).hexdigest(),
                }
                job = {
                    "name": f"{name}-{seed}",
                    "smiles": smiles,
                    "torsion": path,
                    "angle_deg": angle,
                    "method": "b3lyp-d3bj/def2-svp",
                }
                single.append(
                    {
                        **job,
                        "calculation": "prepared_single_point",
                        "reference_geometry": geom,
                    }
                )
                if (
                    (name, seed) in (("train", 719), ("phenoxy", 719))
                    and angle
                    in (
                        -90,
                        30,
                        150,
                    )
                ) or (name == "adduct" and angle in (-90, 45, 180)):
                    relaxed.append(
                        {
                            **job,
                            "calculation": "constrained_optimization",
                            "initial_geometry": geom,
                        }
                    )
    for name, jobs in [("prepared", single), ("relaxed", relaxed)]:
        (out / f"{name}.json").write_text(json.dumps(jobs, indent=2) + "\n")


if __name__ == "__main__":
    main()
