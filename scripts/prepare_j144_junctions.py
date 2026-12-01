"""Independent fragment checks for explicit J144 terminal-atom transfers."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

MODELS = {
    "opls": {
        "formanilide": ("O=CNc1ccccc1", (3, 2, 1, 0)),
        "para-methyl": ("O=CNc1ccc(C)cc1", (3, 2, 1, 0)),
    },
    "pcff": {
        "benzyl-acetate": ("CC(=O)OCc1ccccc1", (1, 3, 4, 5)),
        "benzyl-propionate": ("CCC(=O)OCc1ccccc1", (2, 4, 5, 6)),
    },
}


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)
    for family, models in MODELS.items():
        jobs = []
        for name, (smiles, path) in models.items():
            mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
            if AllChem.EmbedMolecule(
                mol, randomSeed=719
            ) or AllChem.MMFFOptimizeMolecule(mol, maxIters=2000):
                raise ValueError(f"Preparation failed: {name}")
            for angle in range(-120, 181, 60):
                point = Chem.Mol(mol)
                rdMolTransforms.SetDihedralDeg(point.GetConformer(), *path, angle)
                ff = AllChem.MMFFGetMoleculeForceField(
                    point, AllChem.MMFFGetMoleculeProperties(point)
                )
                ff.MMFFAddTorsionConstraint(*path, False, angle, angle, 1000)
                if ff.Minimize(maxIts=3000):
                    raise ValueError(f"Constrained preparation failed: {name}, {angle}")
                file = out / f"{name}-{angle}.mol"
                Chem.MolToMolFile(point, str(file))
                jobs.append(
                    {
                        "name": name,
                        "smiles": smiles,
                        "torsion": path,
                        "angle_deg": angle,
                        "method": "b3lyp-d3bj/def2-svp",
                        "calculation": "prepared_single_point",
                        "reference_geometry": {
                            "path": str(file.resolve()),
                            "sha256": sha256(file.read_bytes()).hexdigest(),
                        },
                    }
                )
        (out / f"{family}.json").write_text(json.dumps(jobs, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    prepare(p.parse_args().out)
