"""Numerical and short periodic-MD checks for the source-bound OPLS v6 profile."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc_profiles import install
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check

NUMERICAL = [
    ("fluorobenzene", "Fc1ccccc1"),
    ("ortho-difluorobenzene", "Fc1ccccc1F"),
    ("hexafluorobenzene", "Fc1c(F)c(F)c(F)c(F)c1F"),
    ("ortho-ethylfluorobenzene", "CCc1c(F)cccc1"),
    ("separate-ring-models", "Fc1ccc(CCCc2cc(F)ccc2F)cc1"),
]
POLYMERS = [
    (
        "para-fluorostyrene",
        "homopolymer",
        {"repeat_units": {"A": "*CC(c1ccc(F)cc1)*"}, "dp": 3},
    ),
    (
        "difluorostyrene",
        "homopolymer",
        {"repeat_units": {"A": "*CC(c1cc(F)ccc1F)*"}, "dp": 3},
    ),
    (
        "fluorostyrene-pe-block",
        "block",
        {
            "repeat_units": {"A": "*CC(c1ccc(F)cc1)*", "B": "*CC*"},
            "blocks": [["A", 2], ["B", 2]],
        },
    ),
    (
        "fluorinated-branch",
        "branched",
        {
            "repeat_units": {"A": "*CC*"},
            "dp": 4,
            "branches": [{"anchor_site": 4, "psmiles": "*CCc1ccc(F)cc1"}],
        },
    ),
]


def source_ring_energy_check(smiles, field, out, lammps):
    """Compare LAMMPS total torsion energy to BOSS 165 on distorted rings.

    For these pure fluorobenzenes all proper dihedrals have a central aromatic
    C-C bond and H/C/F ends. No exported dihedral coefficients are used by the
    independent calculation.
    """
    import math

    import numpy as np

    from island.epoxy.validation import evaluate
    from island.forcefields.assignment import assign_emc_graph
    from island.forcefields.emc_graph import _section

    mol = monomer(smiles, 173)
    xyz = mol.GetConformer().GetPositions()
    xyz += np.random.default_rng(318).normal(0, 0.09, xyz.shape)
    for i, position in enumerate(xyz):
        mol.GetConformer().SetAtomPosition(i, position)
    assignment = assign_emc_graph(mol, "opls", field_dir=field)
    positions = {
        int(r[0]): np.array(list(map(float, r[4:7])))
        for line in _section(assignment.data, "Atoms").splitlines()
        if (r := line.split())
    }
    source = json.loads((field / "profile.json").read_text())["additional_source"]
    v1, v2, v3, v4 = map(float, source["torsion_rows"][0].split()[1:5])
    energies = []
    for line in _section(assignment.data, "Dihedrals").splitlines():
        ids = list(map(int, line.split()[2:6]))
        a, b, c, d = (positions[i] for i in ids)
        n1, n2 = np.cross(a - b, c - b), np.cross(c - b, d - c)
        cosine = float(np.dot(n1, n2) / (np.linalg.norm(n1) * np.linalg.norm(n2)))
        phi = math.acos(max(-1, min(1, cosine)))
        energies.append(
            0.5
            * (
                v1 * (1 + math.cos(phi))
                + v2 * (1 - math.cos(2 * phi))
                + v3 * (1 + math.cos(3 * phi))
                + v4 * (1 - math.cos(4 * phi))
            )
        )
    _, _, _, actual = evaluate(
        out,
        assignment.data,
        assignment.parameters,
        lammps,
        direct_ewald=True,
        ewald_accuracy=1e-10,
        coulomb_table=False,
    )
    expected = sum(energies)
    error = abs(expected - float(actual[2]))
    if not energies or error > 1e-8:
        raise ValueError(f"BOSS ring torsion energy mismatch: {error}")
    return {
        "dihedrals": len(energies),
        "source_torsion": 165,
        "source_energy_kcal_mol": expected,
        "lammps_energy_kcal_mol": float(actual[2]),
        "absolute_error_kcal_mol": error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--case",
        action="append",
        choices=[row[0] for row in NUMERICAL + POLYMERS],
        help="Run selected cases only; default runs every case",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install("opls-polymer-v6", field)
    records = []

    def save():
        (args.out / "checks.json").write_text(json.dumps(records, indent=2) + "\n")

    for name, smiles in NUMERICAL:
        if args.case and name not in args.case:
            continue
        row = {"kind": "numerical", "name": name, "smiles": smiles}
        try:
            row.update(
                numerical_check(
                    monomer(smiles, 173),
                    "opls",
                    field,
                    args.out / name,
                    os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                    ewald_accuracy=1e-10,
                    coulomb_table=False,
                )
            )
            if name in ("fluorobenzene", "ortho-difluorobenzene", "hexafluorobenzene"):
                row["source_torsion_check"] = source_ring_energy_check(
                    smiles,
                    field,
                    args.out / (name + "-source-torsion"),
                    os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                )
            row["passed"] = True
        except Exception as exc:  # noqa: BLE001 - retain every failed check
            row.update(passed=False, error=str(exc))
        records.append(row)
        save()
        print(name, row["passed"], flush=True)
    for name, architecture, polymer in POLYMERS:
        if args.case and name not in args.case:
            continue
        recipe = {
            "schema": 2,
            "components": [
                {
                    "name": name,
                    "count": 2,
                    "architecture": architecture,
                    "polymer": {**polymer, "end_groups": [None, None]},
                }
            ],
            "forcefield": {"name": "opls", "profile": "opls-polymer-v6"},
            "density_g_cm3": 0.3,
            "seed": 173,
            "md": {
                "nvt_steps": 100,
                "npt_steps": 100,
                "production_steps": 100,
                "sample_every": 10,
                "segment_steps": 100,
            },
        }
        row = {"kind": "periodic_md", "name": name, "recipe": recipe}
        destination = args.out / ("md-" + name)
        try:
            result = run_recipe(
                recipe,
                destination,
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
            resumed = run_recipe(
                recipe,
                destination,
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
            row.update(
                passed=result["status"] == "completed" and resumed == result,
                resume_identical=resumed == result,
                result=result,
            )
        except Exception as exc:  # noqa: BLE001 - retain every failed recipe
            row.update(passed=False, error=str(exc))
        records.append(row)
        save()
        print(name, row["passed"], flush=True)
    if not all(row["passed"] for row in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
