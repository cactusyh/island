"""Prepare an independent two-coordinate siloxane bend/torsion test."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from island.epoxy.chemistry import monomer


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)
    jobs = []
    for label, smi, seed in [
        ("hmds", "C[Si](C)(C)O[Si](C)(C)C", 541),
        ("hydride", "C[SiH](C)O[Si](C)(C)C", 719),
    ]:
        mol = monomer(smi, seed)
        path = mol.GetSubstructMatch(Chem.MolFromSmarts("C-[Si]-O-[Si]"))
        for angle in [125, 145, 165]:
            for phi in [-60, 60, 180]:
                m = Chem.Mol(mol)
                rdMolTransforms.SetAngleDeg(m.GetConformer(), *path[1:], angle)
                rdMolTransforms.SetDihedralDeg(m.GetConformer(), *path, phi)
                ff = AllChem.UFFGetMoleculeForceField(m)
                ff.UFFAddAngleConstraint(*path[1:], False, angle, angle, 2000)
                ff.UFFAddTorsionConstraint(*path, False, phi, phi, 2000)
                if ff.Minimize(maxIts=4000):
                    raise ValueError("UFF constrained preparation failed")
                f = out / f"{label}-{angle}-{phi}.mol"
                Chem.MolToMolFile(m, str(f))
                jobs.append(
                    dict(
                        name=label,
                        angle_deg=phi,
                        bend_deg=angle,
                        smiles=smi,
                        torsion=path,
                        method="b3lyp-d3bj/def2-svp",
                        calculation="prepared_single_point",
                        reference_geometry=dict(
                            path=str(f), sha256=sha256(f.read_bytes()).hexdigest()
                        ),
                    )
                )
    (out / "manifest.json").write_text(json.dumps(jobs, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    prepare(p.parse_args().out.resolve())
