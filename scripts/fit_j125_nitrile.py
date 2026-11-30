"""Fit one aromatic nitrile bend against hash-bound, same-geometry J124 energies."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem

REFERENCE_PARAMETER_SHA256 = (
    "7425e61c6dd3894f0f52a0c1c953d39b91308df67b90a4a422821f15da946ad4"
)
MOLECULES = {
    "benzonitrile": "N#Cc1ccccc1",
    "methoxybenzonitrile": "N#Cc1ccc(OC)cc1",
}
GRID = {(0, 0), (5, 0), (5, 90), (10, 0), (10, 90), (20, 0), (20, 90)}


def actual_bend(qm, geometry):
    """Use full-precision QM coordinates, not requested angles or rounded MOL xyz."""
    if sha256(geometry.read_bytes()).hexdigest() != qm["geometry_sha256"]:
        raise ValueError("Changed QM geometry")
    mol = Chem.MolFromMolFile(str(geometry), removeHs=False)
    if mol is None:
        raise ValueError("Invalid QM molecule")
    xyz = np.asarray(qm["geometry_angstrom"], dtype=float)
    if xyz.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid QM coordinates")
    expected = Chem.AddHs(Chem.MolFromSmiles(qm["request"]["smiles"]))
    if Chem.MolToSmiles(mol) != Chem.MolToSmiles(expected):
        raise ValueError("QM molecule does not match declared chemistry")
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts("[c]-[C]#[N]"))
    if len(matches) != 1:
        raise ValueError("Exactly one aromatic terminal nitrile required")
    aryl, carbon, nitrogen = matches[0]
    u, v = xyz[carbon] - xyz[aryl], xyz[nitrogen] - xyz[carbon]
    if min(np.linalg.norm(u), np.linalg.norm(v)) < 0.5:
        raise ValueError("Degenerate nitrile bonds")
    angle = math.atan2(float(np.linalg.norm(np.cross(u, v))), float(np.dot(u, v)))
    if abs(math.degrees(angle) - qm["request"]["bend_deg"]) > 0.02:
        raise ValueError("Actual bend differs from requested grid")
    return angle


def samples(result, qm_root):
    profile = result["profile"]
    if (
        profile["profile"] != "opls-junction-research-v2"
        or profile["installed"]["opls/2024/opls-aa.prm"] != REFERENCE_PARAMETER_SHA256
    ):
        raise ValueError("Fit requires the unchanged v2 reference potential")
    rows = result["points"]
    if len(rows) != 14 or any(r["status"] != "compared" for r in rows):
        raise ValueError("Complete 14-point reference required")
    if {r["request"]["id"] for r in rows} != set(MOLECULES):
        raise ValueError("Unexpected training/holdout set")
    data = []
    for name, smiles in MOLECULES.items():
        selected = [r for r in rows if r["request"]["id"] == name]
        if (
            len(selected) != 7
            or {
                (r["request"]["bend_deg"], r["request"]["azimuth_deg"])
                for r in selected
            }
            != GRID
        ):
            raise ValueError("Incomplete or duplicate grid")
        geometries = {}
        for r in selected:
            req = r["request"]
            if (
                req["smiles"] != smiles
                or req["method"] != "b3lyp-d3bj/def2-svp"
                or req["calculation"] != "prepared_single_point"
                or req["torsion"] != [2, 3, 4, 5]
            ):
                raise ValueError("Mixed QM protocols or chemical identities")
            root = qm_root / f"point-{r['point']:03d}"
            raw = (root / "result.json").read_bytes()
            if sha256(raw).hexdigest() != r["qm_result_sha256"]:
                raise ValueError("Changed QM result")
            qm = json.loads(raw)
            if (
                qm["status"] != "converged"
                or qm["request"] != req
                or qm["energy_hartree"] != r["qm_energy_hartree"]
                or qm["calculation"] != "prepared_single_point"
            ):
                raise ValueError("QM reference does not match comparison")
            geometries[r["point"]] = actual_bend(qm, root / "optimized.mol")
        base = next(r for r in selected if r["request"]["bend_deg"] == 0)
        for r in selected:
            degrees = r["request"]["bend_deg"]
            x = geometries[r["point"]] ** 2 - geometries[base["point"]] ** 2
            q = (r["qm_energy_hartree"] - base["qm_energy_hartree"]) * 627.5094740631
            m = r["mm_energy_kcal_mol"] - base["mm_energy_kcal_mol"]
            if not all(math.isfinite(v) for v in (q, m)):
                raise ValueError("Nonfinite energies")
            data.append(
                {
                    "name": name,
                    "bend_deg": degrees,
                    "azimuth_deg": r["request"]["azimuth_deg"],
                    "actual_bend_deg": math.degrees(geometries[r["point"]]),
                    "delta_bend_rad2": x,
                    "QM_increment_kcal_mol": q,
                    "reference_MM_increment_kcal_mol": m,
                    "fixed_MM_increment_kcal_mol": m - 150 * x,
                    "role": "reference_zero"
                    if degrees == 0
                    else "training"
                    if name == "benzonitrile" and degrees in (5, 10)
                    else "holdout",
                    "qm_result_sha256": r["qm_result_sha256"],
                }
            )
    return data


def solve(data):
    data = [dict(r) for r in data]
    if any(
        not math.isfinite(r[key])
        for r in data
        for key in (
            "delta_bend_rad2",
            "QM_increment_kcal_mol",
            "fixed_MM_increment_kcal_mol",
        )
    ):
        raise ValueError("Nonfinite fit or evaluation data")
    training = [r for r in data if r["role"] == "training"]
    if len(training) != 4:
        raise ValueError("Exactly four training points required")
    denominator = sum(r["delta_bend_rad2"] ** 2 for r in training)
    if denominator <= 0 or not math.isfinite(denominator):
        raise ValueError("Unidentifiable bend fit")
    k = (
        sum(
            r["delta_bend_rad2"]
            * (r["QM_increment_kcal_mol"] - r["fixed_MM_increment_kcal_mol"])
            for r in training
        )
        / denominator
    )
    if not math.isfinite(k) or k <= 0:
        raise ValueError("Nonpositive or nonfinite fitted stiffness")
    installed = round(k, 5)
    for r in data:
        r["predicted_MM_increment_kcal_mol"] = (
            r["fixed_MM_increment_kcal_mol"] + installed * r["delta_bend_rad2"]
        )
        r["error_kcal_mol"] = (
            r["predicted_MM_increment_kcal_mol"] - r["QM_increment_kcal_mol"]
        )
    scores = {}
    for role in ("training", "holdout"):
        selected = [r for r in data if r["role"] == role]
        scores[role] = {
            "points": len(selected),
            "RMSE_kcal_mol": math.sqrt(
                sum(r["error_kcal_mol"] ** 2 for r in selected) / len(selected)
            ),
            "max_abs_error_kcal_mol": max(abs(r["error_kcal_mol"]) for r in selected),
        }
    return {
        "schema": 1,
        "method": "Unweighted one-parameter residual least squares; actual QM angles; theta0=180 degrees; no intercept; all other MM parameters fixed",
        "reference_K_kcal_mol_rad2": 150,
        "unrounded_K_kcal_mol_rad2": k,
        "installed_K_kcal_mol_rad2": installed,
        "scores": scores,
        "samples": data,
        "physical_validation": "not_established",
        "limitations": "Four small-deflection points on one molecule. 20-degree and methoxy holdouts were inspected during diagnosis, are excluded from fitting, and are NOT blind. No QM optimized geometry, frequency, liquid or polymer property validation.",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("comparison", type=Path)
    p.add_argument("qm", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    raw = args.comparison.read_bytes()
    result = solve(samples(json.loads(raw), args.qm))
    result["reference_comparison_sha256"] = sha256(raw).hexdigest()
    with args.out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps({k: v for k, v in result.items() if k != "samples"}, indent=2))


if __name__ == "__main__":
    main()
