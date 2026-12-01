"""Test three local Fourier coefficients against a zero-amplitude diagnostic field.

The unspecialised test fields are temporary and may only evaluate the listed
model compounds. They are never installed as user profiles.
"""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from island.forcefields.emc_graph import _section
from island.forcefields.emc_profiles import install
from scripts.compare_j117_qm import compare
from scripts.prepare_j134_esters import SYSTEMS

TERMS = [
    ("o2s", "c3oe", "c4", "f1"),
    ("c3oe", "c4", "c4", "f1"),
    ("o2s", "c4oe", "c4", "f1"),
]


def field(out, values):
    manifest = install("opls-polymer-research-j131", out)
    prm = out / "opls/2024/opls-aa.prm"
    txt = prm.read_text()
    marker = "ITEM\tEND\t# TORSION\n"
    if txt.count(marker) != 1:
        raise ValueError("Unexpected native table")
    aliases = {"o2s": "o2", "c3oe": "c3o", "c4oe": "c4"}
    rows = [
        "\t".join((*(aliases.get(t, t) for t in types), f"{v:.7f}", "3", "0"))
        for types, v in zip(TERMS, values, strict=True)
    ]
    prm.write_text(txt.replace(marker, "\n".join(rows) + "\n" + marker))

    manifest.update(profile="experimental-ester-fit-fixture", amplitudes=list(values))
    manifest["installed"]["opls/2024/opls-aa.prm"] = sha256(
        prm.read_bytes()
    ).hexdigest()
    (out / "profile.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def basis(point, result):
    a = json.loads((point / "assignment.json").read_text())
    types = {
        int(s[0]): s[-1]
        for s in map(str.split, _section(a["data"], "Atoms").splitlines())
    }
    mol = Chem.AddHs(Chem.MolFromSmiles(result["request"]["smiles"]))
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, pos in enumerate(result["geometry_angstrom"]):
        conf.SetAtomPosition(i, pos)
    b = np.zeros(len(TERMS))
    for line in _section(a["data"], "Dihedrals").splitlines():
        atom_ids = line.split()[2:6]
        labels = tuple(types[int(i)] for i in atom_ids)
        for n, term in enumerate(TERMS):
            if labels in (term, term[::-1]):
                phi = rdMolTransforms.GetDihedralRad(
                    conf, *(a["site_groups"][i][0] for i in atom_ids)
                )
                b[n] += (1 + np.cos(3 * phi)) / 2
    return b


def check_design(jobs, training):
    seen = set()
    for job in jobs:
        model, seed = job["name"].rsplit("-", 1)
        smiles, path = SYSTEMS[model]
        key = (model, seed, job["angle_deg"])
        if (
            job["smiles"] != smiles
            or tuple(job["torsion"]) != path
            or seed not in ("173", "719")
            or job["method"] != "b3lyp-d3bj/def2-svp"
            or key in seen
        ):
            raise ValueError("Unexpected or duplicate ester reference")
        seen.add(key)
    if training:
        expected = {
            (name, seed, angle)
            for name in SYSTEMS
            if name != "alkoxy-propionate-holdout"
            for seed in ("173", "719")
            for angle in (0, 30, 60)
        }
        if seen != expected or any(
            j["calculation"] != "prepared_single_point" for j in jobs
        ):
            raise ValueError("A complete frozen prepared panel is required to fit")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("qm", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--coefficients",
        type=Path,
        help="Evaluate frozen training coefficients on new geometries",
    )
    args = p.parse_args()
    jobs = json.loads((args.qm / "manifest.json").read_text())
    check_design(jobs, training=args.coefficients is None)
    args.out.mkdir(parents=True, exist_ok=False)
    zero = args.out / "zero"
    zero.mkdir()
    manifest = field(zero / "field", [0.0] * 3)
    compare(args.qm, zero, zero / "field", manifest)
    rows = json.loads((zero / "comparison.json").read_text())["points"]
    by_name = {}
    for r in rows:
        if r["status"] != "compared":
            raise ValueError(
                f"Incomplete native reference at {r['point']}: {r.get('diagnostic')}"
            )
        folder = f"point-{r['point']:03d}"
        q = json.loads((args.qm / folder / "result.json").read_text())
        b = basis(zero / folder, q)
        by_name.setdefault(r["request"]["name"], []).append(
            [*b, r["qm_relative_kcal_mol"], r["mm_relative_kcal_mol"]]
        )
    if args.coefficients:
        frozen = json.loads(args.coefficients.read_text())
        if frozen["terms"] != list(map(list, TERMS)):
            raise ValueError("Frozen torsion labels or order changed")
        fit = frozen["V3_kcal_mol"]
        if len(fit) != len(TERMS) or not np.isfinite(fit).all():
            raise ValueError("Invalid frozen amplitudes")
    else:
        # Reference conformer 173 only. Reserve the independent 719 start and
        # both alkyl-substituted molecules; every scan has its own energy zero.
        train = []
        for name, points in by_name.items():
            if name.endswith("-173") and "holdout" not in name:
                arr = np.array(points)
                train.extend(arr - arr.mean(axis=0))
        train = np.asarray(train)
        coeff, _, rank, _ = np.linalg.lstsq(
            train[:, :3], train[:, 3] - train[:, 4], rcond=None
        )
        if rank != 3:
            raise ValueError("Training data do not distinguish the three amplitudes")
        fit = np.round(coeff, 7).tolist()
    final = args.out / "fit"
    final.mkdir()
    manifest = field(final / "field", fit)
    groups = compare(args.qm, final, final / "field", manifest)
    # The actual rerun must agree with predicted same-geometry energy changes.
    checked = json.loads((final / "comparison.json").read_text())["points"]
    for name, values in by_name.items():
        x = np.array(values)
        predicted = x[:, 4] + x[:, :3] @ fit
        actual = [
            r["mm_relative_kcal_mol"] for r in checked if r["request"]["name"] == name
        ]
        if not np.allclose(predicted - predicted.min(), actual, rtol=0, atol=0.002):
            raise ValueError("Native energies disagree with analytic Fourier sum")
    (args.out / "fit.json").write_text(
        json.dumps(
            {
                "terms": TERMS,
                "V3_kcal_mol": fit,
                "groups": groups,
                "training": "seed 173, excluding holdout molecules, prepared scans only",
                "raw_basis_qm_mm": by_name,
            },
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
