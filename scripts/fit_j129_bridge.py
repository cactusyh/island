"""Fit one threefold Fourier coefficient on the rotating CF3, using full MM residuals."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from island.forcefields.emc_graph import _section


def fit(qm, mm):
    comparison = json.loads((mm / "comparison.json").read_text())
    profile = comparison["profile"]
    if (
        profile["profile"] != "opls-fluoro-bridge-v1"
        or profile["extension"]["V3_kcal_mol"] != 0
    ):
        raise ValueError("The fit requires the zero-amplitude reference field")
    values = []
    for r in comparison["points"]:
        folder = f"point-{r['point']:03}"
        result = (qm / folder / "result.json").read_bytes()
        if (
            r["status"] != "compared"
            or sha256(result).hexdigest() != r["qm_result_sha256"]
        ):
            raise ValueError("Missing or changed QM reference")
        ref = json.loads(result)
        if (
            ref["request"] != r["request"]
            or r["request"]["smiles"] != "FC(F)(F)C(c1ccccc1)C(F)(F)F"
        ):
            raise ValueError("Unexpected chemical identity")
        mol = Chem.MolFromMolFile(str(qm / folder / "optimized.mol"), removeHs=False)
        conf = mol.GetConformer()
        for i, pos in enumerate(ref["geometry_angstrom"]):
            conf.SetAtomPosition(i, pos)
        a = json.loads((mm / folder / "assignment.json").read_text())
        if a["field_sha256"] != profile["installed"]:
            raise ValueError("Inconsistent MM field")
        types = {
            int(f[0]): f[-1]
            for line in _section(a["data"], "Atoms").splitlines()
            if (f := line.split())
        }
        phi = []
        for line in _section(a["data"], "Dihedrals").splitlines():
            sites = line.split()[2:6]
            kinds = tuple(types[int(i)] for i in sites)
            if ("c3a", "c4", "c4", "f1bridge") in (kinds, kinds[::-1]):
                phi.append(
                    rdMolTransforms.GetDihedralRad(
                        conf, *(a["site_groups"][i][0] for i in sites)
                    )
                )
        if len(phi) != 6:
            raise ValueError("Expected six scoped propers on the two CF3 groups")
        values.append(
            [
                r["request"]["angle_deg"],
                np.sum((1 + np.cos(3 * np.array(phi))) / 2),
                r["qm_relative_kcal_mol"],
                r["mm_relative_kcal_mol"],
            ]
        )
    angles, basis, q, m = np.array(values).T
    if sorted(angles) != [0, 15, 30, 45, 60, 90]:
        raise ValueError("Incomplete scan")
    x = basis - basis.mean()
    v = round(float(x @ (q - m) / (x @ x)), 5)
    pred = m + v * basis
    pred -= min(pred)
    return {
        "V3_kcal_mol": v,
        "raw_rows_angle_basis_QM_MM": values,
        "prediction": pred.tolist(),
        "same_geometry_rmse": float(np.sqrt(np.mean((pred - q) ** 2))),
        "reference_installed": profile["installed"],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("qm", type=Path)
    p.add_argument("mm", type=Path)
    a = p.parse_args()
    print(json.dumps(fit(a.qm, a.mm), indent=2))
