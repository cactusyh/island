"""Terminal nitrile geometry, native forces, bending-energy conversion and MD."""

import argparse
import json
import math
import os
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from island.epoxy.chemistry import monomer
from island.epoxy.validation import evaluate
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.emc_profiles import install
from island.forcefields.opls_nitrile_junction import PROFILE
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check


def bend(mol, degrees, azimuth):
    """Source bond lengths, defined bend of terminal N; no undefined torsion."""
    mol = Chem.Mol(mol)
    match = mol.GetSubstructMatch(Chem.MolFromSmarts("[c]-[C]#[N]"))
    if len(match) != 3:
        raise ValueError("One aromatic terminal nitrile required")
    aryl, carbon, nitrogen = match
    xyz = mol.GetConformer().GetPositions()
    u = xyz[carbon] - xyz[aryl]
    u /= np.linalg.norm(u)
    neighbor = next(
        a.GetIdx()
        for a in mol.GetAtomWithIdx(aryl).GetNeighbors()
        if a.GetIdx() != carbon and a.GetIsAromatic()
    )
    v = xyz[neighbor] - xyz[aryl]
    v -= np.dot(v, u) * u
    v /= np.linalg.norm(v)
    w = np.cross(u, v)
    theta, phi = math.radians(degrees), math.radians(azimuth)
    center = xyz[aryl] + 1.451 * u
    end = center + 1.157 * (
        math.cos(theta) * u + math.sin(theta) * (math.cos(phi) * v + math.sin(phi) * w)
    )
    mol.GetConformer().SetAtomPosition(carbon, center)
    mol.GetConformer().SetAtomPosition(nitrogen, end)
    return mol, match


def bending_check(field, out, lammps, *, stiffness=150.0):
    records = []
    base = monomer("N#Cc1ccccc1", 173)
    for degrees, azimuth in [(0, 0), (0.001, 0), (5, 0), (5, 90), (10, 0)]:
        mol, _ = bend(base, degrees, azimuth)
        a = assign_emc_graph(mol, "opls", field_dir=field)
        rows, matched, zero_types = [], 0, 0
        for line in a.parameters.splitlines():
            if line.startswith("angle_coeff"):
                c = line.split()
                kinds = tuple(
                    line.partition("# ")[2].strip().replace("c2na", "c2n").split(",")
                )
                if kinds in (("c3a", "c2n", "n1"), ("n1", "c2n", "c3a")):
                    if list(map(float, c[2:4])) != [stiffness, 180.0]:
                        raise ValueError("Selected nitrile bending parameters changed")
                    matched += 1
                else:
                    line = f"angle_coeff {c[1]} 0 0"
            if line.startswith("dihedral_coeff"):
                c = line.split()
                kinds = tuple(
                    line.partition("# ")[2].strip().replace("c2na", "c2n").split(",")
                )
                if kinds in (("c3a", "c3a", "c2n", "n1"), ("n1", "c2n", "c3a", "c3a")):
                    if any(float(x) != 0 for x in c[2:7]):
                        raise ValueError("Terminal proper is not zero")
                    zero_types += 1
            rows.append(line)
        if matched != 1 or zero_types != 1:
            raise ValueError("Required nitrile terms not exercised")
        _, _, forces, energy = evaluate(
            out / f"{degrees}-{azimuth}",
            a.data,
            "\n".join(rows) + "\n",
            lammps,
            direct_ewald=True,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        )
        expected = stiffness * math.radians(degrees) ** 2
        error = abs(float(energy[1]) - expected)
        if (
            not np.isfinite(forces).all()
            or not np.isfinite(energy).all()
            or error > 1e-7
        ):
            raise ValueError(
                f"Linear limit/source bending mismatch: {degrees}, {error}"
            )
        records.append(
            {
                "bend_deg": degrees,
                "azimuth_deg": azimuth,
                "expected_angle_energy_kcal_mol": expected,
                "absolute_error_kcal_mol": error,
                "finite_forces": True,
            }
        )
    return records


def prepare_qm(out, *, molecules=None):
    out.mkdir()
    requests = []
    for name, smiles in (
        molecules
        if molecules is not None
        else [
            ("benzonitrile", "N#Cc1ccccc1"),
            ("methoxybenzonitrile", "N#Cc1ccc(OC)cc1"),
        ]
    ):
        base = monomer(smiles, 173)
        for degrees, azimuth in [
            (0, 0),
            (5, 0),
            (5, 90),
            (10, 0),
            (10, 90),
            (20, 0),
            (20, 90),
        ]:
            mol, _ = bend(base, degrees, azimuth)
            path = (out / f"{name}-{degrees}-{azimuth}.mol").resolve()
            Chem.MolToMolFile(mol, str(path))
            ring_torsion = [2, 3, 4, 5]
            requests.append(
                {
                    "id": name,
                    "smiles": smiles,
                    "method": "b3lyp-d3bj/def2-svp",
                    "calculation": "prepared_single_point",
                    "torsion": ring_torsion,
                    "angle_deg": rdMolTransforms.GetDihedralDeg(
                        mol.GetConformer(), *ring_torsion
                    ),
                    "bend_deg": degrees,
                    "azimuth_deg": azimuth,
                    "reference_geometry": {
                        "path": str(path),
                        "sha256": sha256(path.read_bytes()).hexdigest(),
                        "protocol": "MMFF-started geometry; source nitrile bond lengths and prescribed terminal-N bend. Ring dihedral only checks geometry integrity; NO QM geometry optimization or torsion fit.",
                    },
                }
            )
    (out / "manifest.json").write_text(json.dumps(requests, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install(PROFILE, field)
    prepare_qm(args.out / "qm-input")
    lammps = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    checks = []

    def record(name, call):
        try:
            row = {"name": name, "passed": True, "result": call()}
        except Exception as e:  # noqa: BLE001 -- retain every failed validation
            row = {"name": name, "passed": False, "error": str(e)}
        checks.append(row)
        (args.out / "checks.json").write_text(json.dumps(checks, indent=2) + "\n")
        print(name, row["passed"], flush=True)

    record(
        "linear_limit_and_source_bending",
        lambda: bending_check(field, args.out / "bending", lammps),
    )
    record(
        "force_gradient_and_permutation",
        lambda: numerical_check(
            bend(monomer("N#Cc1ccccc1", 173), 5, 37)[0],
            "opls",
            field,
            args.out / "numerical",
            lammps,
            gradient_site=0,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        ),
    )

    def md():
        recipe = json.loads(
            Path("examples/validation/nitrile_smoke_j124.json").read_text()
        )
        out = args.out / "md"
        a = run_recipe(recipe, out, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"])
        b = run_recipe(recipe, out, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"])
        if a != b or a["status"] != "completed":
            raise ValueError("MD/resume failed")
        return {
            "result": a,
            "resume_identical": True,
            "qualification": "150 fs execution only, not equilibrated material validation",
        }

    record("polymer_MD_resume", md)
    if not all(r["passed"] for r in checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
