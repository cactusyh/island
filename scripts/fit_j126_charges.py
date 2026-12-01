"""Fit charge-conserving imide bond increments to gas-phase HF/6-31G* ESP."""

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

# Single-imide training molecules. The fitting coordinates correspond to
# charge added to carbonyl C from O, N, acyl C, and to the substituent from N.
SCAFFOLDS = {
    "s": "N1C(=O)CCC1=O",
    "p": "N1C(=O)c2ccccc2C1=O",
    "d": "N(C(=O)C)C(=O)C",
}
SUBSTITUENTS = {"m": "C", "a": "c1ccccc1", "h": ""}
MODELS = {
    s + r: prefix + scaffold
    for s, scaffold in SCAFFOLDS.items()
    for r, prefix in SUBSTITUENTS.items()
    if r != "h" or s == "p"
}


def design(mol):
    n = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
    basis = np.zeros((mol.GetNumAtoms(), 4))
    fixed = np.zeros(mol.GetNumAtoms())
    carbonyls = 0
    for a in n.GetNeighbors():
        oxygen = [b for b in a.GetNeighbors() if b.GetAtomicNum() == 8]
        if oxygen:
            carbonyls += 1
            acyl = next(b for b in a.GetNeighbors() if b.GetAtomicNum() == 6)
            for k, donor in enumerate((oxygen[0], n, acyl)):
                basis[a.GetIdx(), k] += 1
                basis[donor.GetIdx(), k] -= 1
        else:
            basis[a.GetIdx(), 3] += 1
            basis[n.GetIdx(), 3] -= 1
    if carbonyls != 2:
        raise ValueError("Two carbonyl carbons required")
    for h in mol.GetAtoms():
        if h.GetAtomicNum() == 1:
            parent = h.GetNeighbors()[0]
            if parent.GetAtomicNum() == 6:
                q = 0.115 if parent.GetIsAromatic() else 0.06
                fixed[h.GetIdx()] = q
                fixed[parent.GetIdx()] -= q
    return fixed, basis


def grid(xyz, radii):
    # Deterministic Fibonacci shells, excluding points inside other atoms'
    # scaled van der Waals spheres. Coordinates below are in angstroms.
    i = np.arange(192) + 0.5
    z = 1 - 2 * i / len(i)
    phi = np.pi * (3 - np.sqrt(5)) * i
    unit = np.column_stack(
        (np.sqrt(1 - z * z) * np.cos(phi), np.sqrt(1 - z * z) * np.sin(phi), z)
    )
    shells = []
    for factor in (1.4, 1.6, 1.8, 2.0):
        points = (xyz[:, None, :] + factor * radii[:, None, None] * unit).reshape(-1, 3)
        distances = np.linalg.norm(points[:, None] - xyz, axis=2)
        shells.append(points[np.all(distances >= factor * radii - 1e-7, axis=1)])
    return np.concatenate(shells)


def calculate(model, out):
    import psi4

    mol = Chem.AddHs(Chem.MolFromSmiles(MODELS[model]))
    if AllChem.EmbedMolecule(mol, randomSeed=173) or AllChem.MMFFOptimizeMolecule(
        mol, maxIters=1000
    ):
        raise ValueError("Reference geometry failed")
    xyz = mol.GetConformer().GetPositions()
    fixed, basis = design(mol)
    atoms = list(mol.GetAtoms())
    qm = psi4.geometry(
        "0 1\n"
        + "\n".join(
            f"{a.GetSymbol()} {x:.12f} {y:.12f} {z:.12f}"
            for a, (x, y, z) in zip(atoms, xyz)
        )
        + "\nunits angstrom\nsymmetry c1\nno_reorient\nno_com"
    )
    psi4.set_num_threads(1)
    psi4.set_memory("1 GB")
    psi4.set_output_file(str(out / "psi4.out"), False)
    psi4.set_options({"scf_type": "df", "e_convergence": 1e-9, "d_convergence": 1e-8})
    energy, wfn = psi4.energy("hf/6-31g*", molecule=qm, return_wfn=True)
    radii = np.array(
        [{1: 1.2, 6: 1.7, 7: 1.55, 8: 1.52}[a.GetAtomicNum()] for a in atoms]
    )
    points = grid(xyz, radii)
    bohr = psi4.constants.bohr2angstroms
    # Psi4 in-memory ESP uses the molecule's input length units for grid
    # coordinates (angstrom here). Potential is in Eh/e.
    esp = np.asarray(
        psi4.core.ESPPropCalc(wfn).compute_esp_over_grid_in_memory(
            psi4.core.Matrix.from_array(points)
        )
    )
    coulomb = bohr / np.linalg.norm(points[:, None] - xyz, axis=2)
    coeff, _, rank, sv = np.linalg.lstsq(
        coulomb @ basis, esp - coulomb @ fixed, rcond=None
    )
    if rank != 4 or not np.isfinite(coeff).all():
        raise ValueError("Unidentifiable charge increments")
    charges = fixed + basis @ coeff
    np.savez_compressed(
        out / "esp.npz", xyz=xyz, grid=points, esp=esp, fixed=fixed, basis=basis
    )
    report = {
        "smiles": MODELS[model],
        "coefficients": coeff.tolist(),
        "atom_charges": charges.tolist(),
        "points": len(points),
        "energy_hartree": energy,
        "method": "HF/6-31G*",
        "singular_values": sv.tolist(),
        "esp_rmse_au": float(np.mean((esp - coulomb @ charges) ** 2) ** 0.5),
        "psi4": psi4.__version__,
    }
    (out / "fit.json").write_text(json.dumps(report, indent=2) + "\n")


def joint_fit(refs):
    """Fit shared carbonyl/N increments, acyl scaffold and N-substituent effects."""
    names = ("oxygen", "nitrogen", "s", "p", "d", "m", "a", "h")
    matrices, targets = [], []
    for model, smiles in MODELS.items():
        reference = json.loads((refs / model / "fit.json").read_text())
        if reference["smiles"] != smiles or reference["method"] != "HF/6-31G*":
            raise ValueError(f"Unexpected ESP reference for {model}")
        fixed, basis = design(Chem.AddHs(Chem.MolFromSmiles(smiles)))
        with np.load(refs / model / "esp.npz", allow_pickle=False) as data:
            if (
                not np.array_equal(basis, data["basis"])
                or not np.array_equal(fixed, data["fixed"])
                or data["xyz"].shape != (len(fixed), 3)
                or data["grid"].shape != (reference["points"], 3)
                or data["esp"].shape != (reference["points"],)
            ):
                raise ValueError(f"Changed atom ordering or ESP grid for {model}")
            coulomb = 0.52917721067 / np.linalg.norm(
                data["grid"][:, None] - data["xyz"], axis=2
            )
            matrix = np.zeros((len(coulomb), len(names)))
            matrix[:, [0, 1, names.index(model[0]), names.index(model[1])]] = (
                coulomb @ data["basis"]
            )
            matrices.append(matrix / np.sqrt(len(matrix)))
            targets.append(
                (data["esp"] - coulomb @ data["fixed"]) / np.sqrt(len(matrix))
            )
    values, _, rank, _ = np.linalg.lstsq(
        np.vstack(matrices), np.concatenate(targets), rcond=None
    )
    if rank != len(names) or not np.isfinite(values).all():
        raise ValueError("Charge model is unidentifiable")
    installed = np.round(values, 4)
    return {
        "increments": dict(zip(names, installed.tolist())),
        "per_molecule_esp_rmse_au": {
            m: float(np.linalg.norm(x @ installed - y))
            for m, x, y in zip(MODELS, matrices, targets, strict=True)
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=[*MODELS, "joint"])
    p.add_argument("out", type=Path)
    args = p.parse_args()
    if args.model == "joint":
        print(json.dumps(joint_fit(args.out), indent=2))
    else:
        args.out.mkdir(parents=True, exist_ok=False)
        calculate(args.model, args.out.resolve())
