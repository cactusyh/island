"""Report absolute local geometry errors from the J117 paired constrained minima."""

import argparse
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem


def measure(mol, xyz):
    nitrogen = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
    adjacent = list(nitrogen.GetNeighbors())
    n = xyz[nitrogen.GetIdx()]
    a, b, c = xyz[[site.GetIdx() for site in adjacent]]
    normal = np.cross(b - a, c - a)
    values = {
        "N_distance_from_neighbor_plane_A": [
            abs((n - a) @ normal) / np.linalg.norm(normal)
        ],
        "C_equals_O_A": [],
        "N_to_carbonyl_C_A": [],
        "N_to_substituent_A": [],
    }
    for site in adjacent:
        point = xyz[site.GetIdx()]
        oxygens = [x for x in site.GetNeighbors() if x.GetAtomicNum() == 8]
        if oxygens:
            values["C_equals_O_A"].append(
                np.linalg.norm(xyz[oxygens[0].GetIdx()] - point)
            )
            values["N_to_carbonyl_C_A"].append(np.linalg.norm(n - point))
        else:
            values["N_to_substituent_A"].append(np.linalg.norm(n - point))
    return values


def compare(qm, mm):
    comparison = json.loads((mm / "comparison.json").read_text())
    if comparison["profile"]["profile"] != "opls-imide-research-v1":
        raise ValueError("J126 MM scan required")
    errors = defaultdict(lambda: defaultdict(list))
    for row in comparison["points"]:
        if row["relaxed_mm"]["status"] != "converged":
            raise ValueError("Unconverged scan")
        path = f"point-{row['point']:03}"
        raw = (qm / path / "result.json").read_bytes()
        if sha256(raw).hexdigest() != row["qm_result_sha256"]:
            raise ValueError("QM result changed")
        reference = json.loads(raw)
        mol = Chem.MolFromMolFile(str(mm / path / "relaxed.mol"), removeHs=False)
        original = Chem.MolFromMolFile(str(qm / path / "optimized.mol"), removeHs=False)
        if Chem.MolToSmiles(original, canonical=False) != Chem.MolToSmiles(
            mol, canonical=False
        ):
            raise ValueError("Graph serialization changed")
        first = measure(original, np.asarray(reference["geometry_angstrom"]))
        second = measure(mol, mol.GetConformer().GetPositions())
        for key, value in first.items():
            errors[row["request"]["name"]][key].extend(np.asarray(value) - second[key])
    return {
        name: {
            k: {
                "n": len(x),
                "rms_A": np.sqrt(np.mean(np.square(x))),
                "max_abs_A": np.max(np.abs(x)),
            }
            for k, x in terms.items()
        }
        for name, terms in errors.items()
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("qm", type=Path)
    p.add_argument("mm", type=Path)
    args = p.parse_args()
    print(json.dumps(compare(args.qm, args.mm), indent=2, allow_nan=False))
