"""Build a matched set of restrained ester conformers and multistart QM controls."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

SYSTEMS = {
    # End atoms are the ester single-bond O (or carbonyl C) and one terminal F.
    "acyl-CF3": ("COC(=O)C(F)(F)F", (1, 2, 4, 5)),
    "acyl-CF2": ("COC(=O)C(F)(F)C(F)(F)F", (1, 2, 4, 5)),
    "perfluoro-tail": ("COC(=O)C(F)(F)C(F)(F)F", (2, 4, 7, 8)),
    "alkoxy-CF3": ("CC(=O)OCC(F)(F)F", (3, 4, 5, 6)),
    "alkoxy-propionate-holdout": ("CCC(=O)OCC(F)(F)F", (4, 5, 6, 7)),
    "acyl-ethyl-holdout": ("CCOC(=O)C(F)(F)F", (2, 3, 5, 6)),
    "alkoxy-branched-holdout": ("CC(=O)OC(C(F)(F)F)C(F)(F)F", (3, 4, 5, 6)),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--linear-holdout",
        action="store_true",
        help="Run the independent acyl-substituted linear alkoxy transfer test",
    )
    a = p.parse_args()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    rigid, relaxed = [], []
    for name, (smiles, path) in SYSTEMS.items():
        if (name == "alkoxy-propionate-holdout") != a.linear_holdout:
            continue
        for seed in (173, 719):
            mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
            if AllChem.EmbedMolecule(
                mol, randomSeed=seed
            ) or AllChem.MMFFOptimizeMolecule(mol, maxIters=2000):
                raise ValueError(f"Start failed for {name}")
            for angle in (0, 30, 60):
                point = Chem.Mol(mol)
                rdMolTransforms.SetDihedralDeg(point.GetConformer(), *path, angle)
                ff = AllChem.MMFFGetMoleculeForceField(
                    point, AllChem.MMFFGetMoleculeProperties(point)
                )
                ff.MMFFAddTorsionConstraint(*path, False, angle, angle, 200.0)
                if ff.Minimize(maxIts=3000):
                    raise ValueError(f"MMFF preparation failed for {name}")
                geom = out / f"{name}-{seed}-{angle}.mol"
                Chem.MolToMolFile(point, str(geom))
                ref = {
                    "path": str(geom),
                    "sha256": sha256(geom.read_bytes()).hexdigest(),
                }
                job = {
                    "name": f"{name}-{seed}",
                    "smiles": smiles,
                    "torsion": path,
                    "angle_deg": angle,
                    "method": "b3lyp-d3bj/def2-svp",
                }
                rigid.append(
                    {
                        **job,
                        "calculation": "prepared_single_point",
                        "reference_geometry": ref,
                    }
                )
                if name in (
                    "acyl-CF3",
                    "acyl-ethyl-holdout",
                    "alkoxy-propionate-holdout",
                ) and angle in (0, 60):
                    relaxed.append(
                        {
                            **job,
                            "calculation": "constrained_optimization",
                            "initial_geometry": ref,
                        }
                    )
    for name, jobs in (("prepared", rigid), ("relaxed", relaxed)):
        (out / (name + ".json")).write_text(json.dumps(jobs, indent=2) + "\n")


if __name__ == "__main__":
    main()
