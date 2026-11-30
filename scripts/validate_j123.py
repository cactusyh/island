"""Numerical/native MD qualification of explicit cyclic-acetal and research models."""

import argparse
import json
import math
import os
from pathlib import Path

import numpy as np

from island.epoxy.chemistry import monomer
from island.epoxy.validation import evaluate
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.emc_graph import _section
from island.forcefields.emc_profiles import install
from island.forcefields.opls_junction_research import PROFILE, TRANSFERS
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check


def transfer_energy(field, out, lammps, smiles, transfer):
    """Isolate new native dihedrals; compare to independently evaluated OPLS Vn."""
    mol = monomer(smiles, 173)
    xyz = mol.GetConformer().GetPositions() + np.random.default_rng(318).normal(
        0, 0.09, (mol.GetNumAtoms(), 3)
    )
    for i, pos in enumerate(xyz):
        mol.GetConformer().SetAtomPosition(i, pos)
    assignment = assign_emc_graph(mol, "opls", field_dir=field)
    target = tuple(transfer["target"])
    types, rows = set(), []
    for line in assignment.parameters.splitlines():
        if line.startswith("dihedral_coeff"):
            cols = line.split()
            quartet = tuple(line.partition("# ")[2].strip().split(","))
            # Export retains original charge class names; translate aliases.
            quartet = tuple({"c3oe": "c3o", "o2s": "o2"}.get(t, t) for t in quartet)
            if quartet in (target, target[::-1]):
                types.add(int(cols[1]))
            else:
                line = f"dihedral_coeff {cols[1]} 0 0 0 0 0"
        rows.append(line)
    if not types:
        raise ValueError("New torsion not exercised by native export")
    positions = {
        int(c[0]): np.array(list(map(float, c[4:7])))
        for line in _section(assignment.data, "Atoms").splitlines()
        if (c := line.split())
    }
    energies = []
    for line in _section(assignment.data, "Dihedrals").splitlines():
        c = list(map(int, line.split()[:6]))
        if c[1] not in types:
            continue
        p, q, r, s = (positions[i] for i in c[2:6])
        a, b = np.cross(p - q, r - q), np.cross(r - q, s - r)
        phi = math.acos(
            float(np.clip(-np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))
        )
        energies.append(
            sum(
                0.5 * v * (1 + (-1) ** (n + 1) * math.cos(n * phi))
                for n, v in enumerate(transfer["coefficients"], 1)
            )
        )
    _, _, _, actual = evaluate(
        out,
        assignment.data,
        "\n".join(rows) + "\n",
        lammps,
        direct_ewald=True,
        ewald_accuracy=1e-10,
        coulomb_table=False,
    )
    error = abs(sum(energies) - float(actual[2]))
    if error > 1e-8 or not energies:
        raise ValueError(f"Independent transfer energy mismatch: {error}")
    return {
        "dihedrals": len(energies),
        "OPLS_formula_energy_kcal_mol": sum(energies),
        "absolute_error_kcal_mol": error,
        "qualification": "Numerical conversion only, not validation of the chemical analogy",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install(PROFILE, field)
    lammps = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    report = {"model": PROFILE, "physical_validation": "not_established", "checks": []}

    def record(name, callback):
        try:
            result = {"name": name, "passed": True, "result": callback()}
        except Exception as exc:  # noqa: BLE001 -- retain unsuccessful qualification
            result = {"name": name, "passed": False, "error": str(exc)}
        report["checks"].append(result)
        (args.out / "checks.json").write_text(json.dumps(report, indent=2) + "\n")
        print(name, result["passed"], flush=True)

    for transfer, smiles in zip(
        TRANSFERS, ("O=C(c1ccccc1)c1ccccc1", "O=C(Oc1ccccc1)c1ccccc1"), strict=True
    ):
        name = transfer["id"]
        record(
            name + "_conversion",
            lambda s=smiles, t=transfer, n=name: transfer_energy(
                field, args.out / (n + "-conversion"), lammps, s, t
            ),
        )
        record(
            name + "_forces",
            lambda s=smiles, n=name: numerical_check(
                monomer(s, 173),
                "opls",
                field,
                args.out / (n + "-forces"),
                lammps,
                gradient_site=1,  # carbonyl C belongs to each newly added quartet
                ewald_accuracy=1e-10,
                coulomb_table=False,
            ),
        )
    record(
        "acetal_forces",
        lambda: numerical_check(
            monomer("COC1CCCCO1", 173),
            "opls",
            field,
            args.out / "acetal-forces",
            lammps,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        ),
    )
    for name in ("aryl_junctions", "cyclic_acetal"):
        recipe = json.loads(
            Path(f"examples/validation/{name}_smoke_j123.json").read_text()
        )

        def md(recipe=recipe, name=name):
            destination = args.out / (name + "-md")
            first = run_recipe(
                recipe, destination, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"]
            )
            resumed = run_recipe(
                recipe, destination, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"]
            )
            if first != resumed or first["status"] != "completed":
                raise ValueError("MD/resume failed")
            return {
                "result": first,
                "resume_identical": True,
                "purpose": "150 fs smoke only; no equilibration or property claim",
            }

        record(name + "_MD", md)
    if not all(c["passed"] for c in report["checks"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
