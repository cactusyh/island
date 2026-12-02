"""Frozen training/holdout ESP and native-basis torsion calibration."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from island.epoxy.chemistry import monomer
from island.epoxy.parameters import rows
from island.forcefields import opls_silyl_ether as model
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from scripts.compare_j117_qm import compare
from scripts.fit_j126_charges import grid

MODELS = {
    "methyl-si-o": ("CO[Si](C)(C)C", "C-[Si]-O-C", True),
    "methyl-c-o": ("CO[Si](C)(C)C", "[H]-C-O-[Si]", True),
    "ethyl-c-o": ("CCO[Si](C)(C)C", "C-C-O-[Si]", True),
    "ethyl-si-o": ("CCO[Si](C)(C)C", "C-[Si]-O-C", False),
    "propyl-c-o": ("CCCO[Si](C)(C)C", "C-C-O-[Si]", False),
    "isopropyl-c-o": ("CC(C)O[Si](C)(C)C", "C-C-O-[Si]", False),
}


def validate_scan_identity(jobs):
    """Keep the frozen chemistry, split and scan grid independent of fit values."""
    expected = {
        (name, angle)
        for name, (_, _, train) in MODELS.items()
        for angle in range(-150, 181, 30 if train else 60)
    }
    seen = set()
    for request in jobs:
        key = request["name"], request["angle_deg"]
        if key not in expected or key in seen:
            raise ValueError("Unexpected or duplicate calibration point")
        smiles, smarts, _ = MODELS[key[0]]
        path = Chem.AddHs(Chem.MolFromSmiles(smiles)).GetSubstructMatch(
            Chem.MolFromSmarts(smarts)
        )
        if (
            request["smiles"] != smiles
            or tuple(request["torsion"]) != path
            or request["method"] != "b3lyp-d3bj/def2-svp"
            or request["calculation"] != "prepared_single_point"
        ):
            raise ValueError("Calibration chemistry, path or quantum protocol changed")
        seen.add(key)
    if seen != expected:
        raise ValueError(
            "Complete training and independent confirmation curves required"
        )


def fixture(out, increment, coeff):
    manifest = install(model.PARENT, out)
    for ext, transform in (
        ("top", model.typing),
        ("prm", lambda t: model.with_parameters(t, increment, coeff)),
    ):
        key = f"opls/2024/opls-aa.{ext}"
        path = out / key
        path.write_text(transform(path.read_text()))
        manifest["installed"][key] = sha256(path.read_bytes()).hexdigest()
    manifest.update(
        profile="J150-diagnostic-fixture",
        model_status="unqualified_calibration",
        O_increment=increment,
        coefficients=coeff,
    )
    (out / "profile.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def esp(out):
    import psi4

    out.mkdir(parents=True, exist_ok=False)
    field = out / "zero"
    fixture(field, 0.0, [0.0] * 5)
    records, matrices, targets = [], [], []
    cases = [
        ("CO[Si](C)(C)C", 173, True),
        ("CO[Si](C)(C)C", 719, True),
        ("CCO[Si](C)(C)C", 173, True),
        ("CCO[Si](C)(C)C", 719, True),
        ("CCCO[Si](C)(C)C", 541, False),
        ("CC(C)O[Si](C)(C)C", 541, False),
    ]
    for index, (smi, seed, train) in enumerate(cases):
        mol = monomer(smi, seed)
        xyz = mol.GetConformer().GetPositions()
        assignment = assign_polymer_parameters(mol, "opls", field_dir=field)
        charges = {int(r[0]): float(r[3]) for r in rows(assignment.data, "Atoms")}
        fixed = np.array(
            [charges[assignment.site_to_atom_id[i]] for i in range(len(xyz))]
        )
        oxygen, silicon = mol.GetSubstructMatch(Chem.MolFromSmarts("O-[Si]"))
        points = grid(
            xyz,
            np.array(
                [
                    {1: 1.2, 6: 1.7, 8: 1.52, 14: 2.1}[a.GetAtomicNum()]
                    for a in mol.GetAtoms()
                ]
            ),
        )
        geometry = (
            "0 1\n"
            + "\n".join(
                f"{a.GetSymbol()} {x:.12f} {y:.12f} {z:.12f}"
                for a, (x, y, z) in zip(mol.GetAtoms(), xyz, strict=True)
            )
            + "\nunits angstrom\nno_reorient\nno_com\nsymmetry c1"
        )
        psi4.set_num_threads(1)
        psi4.set_memory("1 GB")
        psi4.set_output_file(str(out / f"qm-{index}.out"), False)
        psi4.set_options(
            {"scf_type": "df", "e_convergence": 1e-9, "d_convergence": 1e-8}
        )
        energy, wfn = psi4.energy(
            "hf/6-31g*", molecule=psi4.geometry(geometry), return_wfn=True
        )
        potential = np.asarray(
            psi4.core.ESPPropCalc(wfn).compute_esp_over_grid_in_memory(
                psi4.core.Matrix.from_array(points)
            )
        )
        coul = psi4.constants.bohr2angstroms / np.linalg.norm(
            points[:, None] - xyz, axis=2
        )
        x, y = coul[:, oxygen] - coul[:, silicon], potential - coul @ fixed
        matrices.append(x)
        targets.append(y)
        np.savez_compressed(
            out / f"esp-{index}.npz",
            xyz=xyz,
            points=points,
            potential=potential,
            fixed=fixed,
            oxygen=oxygen,
            silicon=silicon,
            design=x,
            target=y,
        )
        records.append(
            {
                "smiles": smi,
                "seed": seed,
                "train": train,
                "energy_hartree": energy,
                "points": len(points),
            }
        )
        psi4.core.clean()
    value = round(
        sum(
            np.mean(x * y)
            for r, x, y in zip(records, matrices, targets, strict=True)
            if r["train"]
        )
        / sum(
            np.mean(x * x) for r, x in zip(records, matrices, strict=True) if r["train"]
        ),
        6,
    )
    for row, x, y in zip(records, matrices, targets, strict=True):
        row.update(
            zero_rmse=float(np.sqrt(np.mean(y * y))),
            fitted_rmse=float(np.sqrt(np.mean((y - x * value) ** 2))),
        )
    (out / "fit.json").write_text(
        json.dumps(
            {"O_increment": value, "method": "HF/6-31G*", "records": records},
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)
    jobs = []
    for name, (smiles, smarts, train) in MODELS.items():
        mol = monomer(smiles, 173 if train else 541)
        path = mol.GetSubstructMatch(Chem.MolFromSmarts(smarts))
        for angle in range(-150, 181, 30 if train else 60):
            m = Chem.Mol(mol)
            rdMolTransforms.SetDihedralDeg(m.GetConformer(), *path, angle)
            ff = AllChem.UFFGetMoleculeForceField(m)
            ff.UFFAddTorsionConstraint(*path, False, angle, angle, 2000)
            if ff.Minimize(maxIts=6000):
                raise ValueError(f"Constrained preparation failed: {name}, {angle}")
            f = out / f"{name}-{angle}.mol"
            Chem.MolToMolFile(m, str(f))
            jobs.append(
                {
                    "name": name,
                    "smiles": smiles,
                    "torsion": path,
                    "angle_deg": angle,
                    "method": "b3lyp-d3bj/def2-svp",
                    "calculation": "prepared_single_point",
                    "reference_geometry": {
                        "path": str(f.resolve()),
                        "sha256": sha256(f.read_bytes()).hexdigest(),
                    },
                }
            )
    (out / "manifest.json").write_text(json.dumps(jobs, indent=2) + "\n")


def fit(qm, charge, out):
    validate_scan_identity(json.loads((qm / "manifest.json").read_text()))
    charge_fit = json.loads(charge.read_text())
    if charge_fit["method"] != "HF/6-31G*" or not np.isfinite(
        charge_fit["O_increment"]
    ):
        raise ValueError("Unexpected charge-fit reference")
    out.mkdir(parents=True, exist_ok=False)
    increment = charge_fit["O_increment"]

    def evaluate(name, coeff):
        work = out / name
        work.mkdir()
        field = work / "field"
        compare(qm, work, field, fixture(field, increment, coeff))
        result = json.loads((work / "comparison.json").read_text())
        if any(r["status"] != "compared" for r in result["points"]):
            raise ValueError("Every QM/native point must be complete")
        return result

    base = evaluate("zero", [0.0] * 5)
    basis = []
    for i in range(5):
        coeff = [0.0] * 5
        coeff[i] = 1.0
        evaluated = evaluate(f"basis-{i}", coeff)
        basis.append(
            [
                r["mm_energy_kcal_mol"] - b["mm_energy_kcal_mol"]
                for r, b in zip(evaluated["points"], base["points"], strict=True)
            ]
        )
    basis = np.array(basis).T
    target = np.array(
        [r["qm_relative_kcal_mol"] - r["mm_relative_kcal_mol"] for r in base["points"]]
    )
    design, values = [], []
    for name, (smiles, smarts, train) in MODELS.items():
        indices = [
            i for i, r in enumerate(base["points"]) if r["request"]["name"] == name
        ]
        if len(indices) != (12 if train else 6) or any(
            base["points"][i]["request"]["smiles"] != smiles for i in indices
        ):
            raise ValueError("Calibration chemistry or scan size changed")
        if train:
            x, y = basis[indices], target[indices]
            design.extend((x - x.mean(axis=0)) / np.sqrt(len(indices)))
            values.extend((y - y.mean()) / np.sqrt(len(indices)))
    coeff, _, rank, sv = np.linalg.lstsq(design, values, rcond=None)
    if rank != 5 or not np.isfinite(coeff).all():
        raise ValueError("Fourier model is not identifiable")
    coeff = np.round(coeff, 7).tolist()
    fitted = evaluate("fit", coeff)
    delta = np.array(
        [
            r["mm_energy_kcal_mol"] - b["mm_energy_kcal_mol"]
            for r, b in zip(fitted["points"], base["points"], strict=True)
        ]
    )
    err = float(np.max(np.abs(delta - basis @ coeff)))
    if err > 0.002:
        raise ValueError("Native Fourier basis reconstruction failed")
    report = {
        "input_sha256": {
            str(p): sha256(p.read_bytes()).hexdigest()
            for p in (charge, qm / "manifest.json")
        },
        "O_increment": increment,
        "coefficients": coeff,
        "rank": int(rank),
        "singular_values": sv.tolist(),
        "native_basis_error": err,
        "zero": base["groups"],
        "fit": fitted["groups"],
        "qualification": "Research diagnostic only; no liquid or vinyl/network validation",
    }
    (out / "result.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["esp", "prepare", "fit"])
    p.add_argument("out", type=Path)
    p.add_argument("--qm", type=Path)
    p.add_argument("--charge", type=Path)
    a = p.parse_args()
    if a.mode == "fit":
        if a.qm is None or a.charge is None:
            p.error("fit requires --qm and --charge")
        fit(a.qm, a.charge, a.out)
    else:
        {"esp": esp, "prepare": prepare}[a.mode](a.out.resolve())
