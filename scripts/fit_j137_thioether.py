"""Fit one S-C-C-O proper to a frozen training scan and evaluate native MM on holdouts."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from island.forcefields import opls_epoxy_thiol as model
from island.forcefields.emc_profiles import install
from scripts.compare_j117_qm import compare
from scripts.prepare_j137_thioether import MODELS


def fixture(out, coefficients):
    m = install(model.PARENT, out)
    for ext, transform in [
        ("prm", lambda txt: model.with_coefficients(txt, coefficients)),
        ("top", model.typing),
    ]:
        key = "opls/2024/opls-aa." + ext
        path = out / key
        path.write_text(transform(path.read_text()))
        m["installed"][key] = sha256(path.read_bytes()).hexdigest()
    m.update(
        profile="J137-calibration-fixture",
        model_status="diagnostic_field",
        V_kcal_mol=coefficients,
    )
    (out / "profile.json").write_text(json.dumps(m, indent=2) + "\n")
    return m


def evaluate(qm, out, values):
    out.mkdir()
    field = out / "field"
    compare(qm, out, field, fixture(field, values))
    r = json.loads((out / "comparison.json").read_text())
    for row in r["points"]:
        if row["status"] != "compared":
            raise ValueError(
                f"Incomplete point {row['point']}: {row.get('diagnostic')}"
            )
    return r


def fit_scans(points, basis, joint=False):
    """Give each complete curve an independent offset and equal fit weight."""
    scans = {"train-173": range(-150, 181, 30)}
    if joint:
        scans.update(
            {
                name: range(-150, 181, 60)
                for name in ("train-719", "phenoxy-719", "ester-719")
            }
        )
    design, target = [], []
    for name, angles in scans.items():
        indices = [
            i
            for i, r in enumerate(points)
            if r["request"]["name"] == name
            and r["request"]["calculation"] == "prepared_single_point"
        ]
        if sorted(points[i]["request"]["angle_deg"] for i in indices) != list(angles):
            raise ValueError(f"Incomplete training scan: {name}")
        x = basis[indices]
        y = np.array(
            [
                points[i]["qm_relative_kcal_mol"] - points[i]["mm_relative_kcal_mol"]
                for i in indices
            ]
        )
        weight = 1 / np.sqrt(len(indices))
        design.extend(weight * (x - x.mean(axis=0)))
        target.extend(weight * (y - y.mean()))
    values, _, rank, _ = np.linalg.lstsq(design, target, rcond=None)
    if rank != 3:
        raise ValueError("Three Fourier harmonics not identifiable")
    return np.round(values, 7).tolist()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("qm", type=Path)
    p.add_argument("out", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--frozen", type=Path)
    mode.add_argument(
        "--joint",
        action="store_true",
        help="Use all four development curves, reserving adduct and ethoxy for confirmation",
    )
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    base = evaluate(a.qm, a.out / "zero", [0.0, 0.0, 0.0])
    basis = []
    for row in base["points"]:
        req = row["request"]
        mol, path = MODELS[req["name"].rsplit("-", 1)[0]]
        if (
            req["smiles"] != mol
            or tuple(req["torsion"]) != path
            or req["method"] != "b3lyp-d3bj/def2-svp"
        ):
            raise ValueError("Unexpected reference chemistry")
        reference = json.loads(
            (a.qm / f"point-{row['point']:03d}" / "result.json").read_text()
        )
        phi = np.deg2rad(reference["actual_angle_deg"])
        basis.append(
            (1 + np.array([np.cos(phi), -np.cos(2 * phi), np.cos(3 * phi)])) / 2
        )
    basis = np.array(basis)
    if a.frozen:
        coeff = json.loads(a.frozen.read_text())["V_kcal_mol"]
    else:
        coeff = fit_scans(base["points"], basis, joint=a.joint)
    fit = evaluate(a.qm, a.out / "fit", coeff)
    # One target proper in each fragment. Verify sign, multiplicity and phase
    # against actual changes in the exported LAMMPS potential at each QM geometry.
    delta = np.array(
        [
            f["mm_energy_kcal_mol"] - b["mm_energy_kcal_mol"]
            for b, f in zip(base["points"], fit["points"], strict=True)
        ]
    )
    err = float(np.max(np.abs(delta - basis @ coeff)))
    if err > 0.002:
        raise ValueError(f"Native Fourier increment disagrees: {err}")
    (a.out / "result.json").write_text(
        json.dumps(
            {
                "V_kcal_mol": coeff,
                "coefficient_source": "frozen"
                if a.frozen
                else ("four development curves" if a.joint else "train-173"),
                "max_increment_error_kcal_mol": err,
                "zero": base["groups"],
                "fit": fit["groups"],
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
