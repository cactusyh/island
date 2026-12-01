"""Residual proper-torsion fits on J126 same-geometry gas-phase energies."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
from scipy.optimize import lsq_linear

from island.forcefields.emc_graph import _section

# model, fitted ordered quartet, Fourier orders, reference OPLS amplitudes
TARGETS = {
    "NMe_acyclic": ("dm", ("c4", "cidm", "nidm", "cidm"), (1, 2), (2.3, 6.089)),
    "NPh_phthalimide": ("pa", ("c3a", "c3a", "nipa", "cipa"), (2, 4), (2.1, 0.0)),
    "Nethyl_succinimide": ("sm", ("c4", "c4", "nism", "cism"), (2, 4), (0.462, 0.0)),
}


def features(qm, mm, point, model, quartet, orders, *, relaxed=False):
    """Evaluate every matching proper and both N-acyl bonds at actual QM coordinates."""
    folder = f"point-{point['point']:03d}"
    result = (qm / folder / "result.json").read_bytes()
    if sha256(result).hexdigest() != point["qm_result_sha256"]:
        raise ValueError("QM result digest mismatch")
    ref = json.loads(result)
    if ref["request"] != point["request"]:
        raise ValueError("QM identity mismatch")
    assignment = json.loads((mm / folder / "assignment.json").read_text())
    data = assignment["data"]
    mol = Chem.MolFromMolFile(str(qm / folder / "optimized.mol"), removeHs=False)
    xyz = np.array(ref["geometry_angstrom"])
    if relaxed:
        xyz = (
            Chem.MolFromMolFile(str(mm / folder / "relaxed.mol"), removeHs=False)
            .GetConformer()
            .GetPositions()
        )
    conf = mol.GetConformer()
    for i, pos in enumerate(xyz):
        conf.SetAtomPosition(i, pos)
    sites = {int(i): group[0] for i, group in assignment["site_groups"].items()}
    kinds = {
        int(row[0]): row[-1]
        for line in _section(data, "Atoms").splitlines()
        if (row := line.split())
    }
    lengths = []
    for line in _section(data, "Bonds").splitlines():
        i, j = map(int, line.split()[2:4])
        if {kinds[i], kinds[j]} == {"ni" + model, "ci" + model}:
            lengths.append(float(np.linalg.norm(xyz[sites[i]] - xyz[sites[j]])))
    angles = []
    for line in _section(data, "Dihedrals").splitlines():
        ids = list(map(int, line.split()[2:6]))
        types = tuple(kinds[i] for i in ids)
        if quartet in (types, types[::-1]):
            angles.append(
                rdMolTransforms.GetDihedralRad(conf, *(sites[i] for i in ids))
            )
    if len(lengths) != 2 or not angles:
        raise ValueError("Incomplete fitted motif")
    basis = [
        float(np.sum(0.5 * (1 + (-1) ** (n + 1) * np.cos(n * np.array(angles)))))
        for n in orders
    ]
    relaxed_mol = mm / folder / "relaxed.mol"
    length_delta = None
    if point["relaxed_mm"]["status"] == "converged":
        other = (
            Chem.MolFromMolFile(str(relaxed_mol), removeHs=False)
            .GetConformer()
            .GetPositions()
        )
        n = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
        carbonyls = [
            b
            for b in n.GetNeighbors()
            if any(a.GetAtomicNum() == 8 for a in b.GetNeighbors())
        ]
        length_delta = float(
            np.mean(lengths)
            - np.mean(
                [
                    np.linalg.norm(other[n.GetIdx()] - other[c.GetIdx()])
                    for c in carbonyls
                ]
            )
        )
    return lengths, basis, length_delta


def fit(points, qm, mm, name):
    model, quartet, orders, reference = TARGETS[name]
    data = [p for p in points if p["request"]["name"] == name]
    if len(data) != (4 if model == "sm" else 7) or any(
        p["status"] != "compared" for p in data
    ):
        raise ValueError("Incomplete source scan")
    lengths, basis, deltas = zip(
        *(features(qm, mm, p, model, quartet, orders) for p in data), strict=True
    )
    q = np.array([p["qm_relative_kcal_mol"] for p in data])
    m = np.array([p["mm_relative_kcal_mol"] for p in data])
    # Use low-energy constrained minima for the mean bond-length bias.
    r0 = (
        round(1.335 + np.mean([x for x, y in zip(deltas, q) if y <= 3]), 5)
        if all(d is not None for d in deltas)
        else 1.335
    )
    lengths = np.array(lengths)
    bonded = 490 * np.sum((lengths - r0) ** 2 - (lengths - 1.335) ** 2, axis=1)
    x = np.array(basis)
    target = q - m - bonded
    # Free energy offset per molecule. Weak shrinkage and bounded corrections
    # limit flexibility on sparse scans; Vn is in kcal/mol, not Vn/2.
    solution = lsq_linear(
        np.vstack((x - x.mean(axis=0), 0.3 * np.eye(len(orders)))),
        np.r_[target - target.mean(), np.zeros(len(orders))],
        bounds=(-6, 6),
    )
    values = np.round(np.array(reference) + solution.x, 5)
    pred = m + bonded + x @ (values - reference)
    pred -= min(pred)
    return {
        "model": model,
        "quartet": quartet,
        "orders": orders,
        "V": values.tolist(),
        "r0": r0,
        "qm": q.tolist(),
        "reference_mm": m.tolist(),
        "predicted_mm": pred.tolist(),
        "training_rmse": float(np.mean((q - pred) ** 2) ** 0.5),
    }


def refine(source, candidate, qm, mm, name):
    """One damped envelope-gradient step using converged restrained MM energies."""
    model, quartet, orders, _ = TARGETS[name]
    data = [p for p in source["points"] if p["request"]["name"] == name]
    if len(data) != 7 or any(p["relaxed_mm"]["status"] != "converged" for p in data):
        raise ValueError("Incomplete constrained minima")
    q = np.asarray([p["qm_relative_kcal_mol"] for p in data])
    blocks = []
    residual = []
    for relaxed, weight in [(False, 0.25), (True, 1.0)]:
        x = np.array(
            [
                features(qm, mm, p, model, quartet, orders, relaxed=relaxed)[1]
                for p in data
            ]
        )
        m = np.array(
            [
                p["relaxed_mm"]["relative_energy_kcal_mol"]
                if relaxed
                else p["mm_relative_kcal_mol"]
                for p in data
            ]
        )
        blocks.append(weight * (x - x.mean(axis=0)))
        residual.extend(weight * ((q - m) - (q - m).mean()))
    # Trust region on the linearization at the current relaxed minima.
    x = np.vstack((*blocks, 0.5 * np.eye(len(orders))))
    step = lsq_linear(x, np.r_[residual, np.zeros(len(orders))], bounds=(-2.0, 2.0)).x
    return np.round(np.array(candidate["V"]) + step, 5).tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("j117_qm", "j117_mm", "j126_qm", "j126_mm"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--relaxed-step", type=Path)
    args = parser.parse_args()
    output = {}
    for qm, mm, names in [
        (args.j117_qm, args.j117_mm, list(TARGETS)[:2]),
        (args.j126_qm, args.j126_mm, list(TARGETS)[2:]),
    ]:
        source = json.loads((mm / "comparison.json").read_text())
        if source["profile"]["profile"] != "opls-imide-research-v1":
            raise ValueError("J126 reference required")
        for name in names:
            output[name] = fit(source["points"], qm, mm, name)
    if args.relaxed_step:
        report = json.loads((args.relaxed_step / "comparison.json").read_text())
        for name in list(TARGETS)[:2]:
            output[name]["refined_V"] = refine(
                report, output[name], args.j117_qm, args.relaxed_step, name
            )
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
