"""Independent source torsion energy, native gradients and a short PE/pyridine run."""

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
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check


def source_ring_energy(field, out, lammps):
    mol = monomer("c1ccncc1", 173)
    xyz = mol.GetConformer().GetPositions() + np.random.default_rng(318).normal(
        0, 0.09, (mol.GetNumAtoms(), 3)
    )
    for i, position in enumerate(xyz):
        mol.GetConformer().SetAtomPosition(i, position)
    a = assign_emc_graph(mol, "opls", field_dir=field)
    source = json.loads((field / "profile.json").read_text())["additional_source"]
    values = [
        list(map(float, row.split()[1:5])) for row in source["pyridine_torsion_rows"]
    ]
    if len(values) != 2 or values[0] != values[1]:
        raise ValueError("CA-CA and NC-CA source torsions must be checked separately")
    v1, v2, v3, v4 = values[0]
    positions = {
        int(r[0]): np.array(list(map(float, r[4:7])))
        for line in _section(a.data, "Atoms").splitlines()
        if (r := line.split())
    }
    energies = []
    for line in _section(a.data, "Dihedrals").splitlines():
        ids = list(map(int, line.split()[2:6]))
        p, q, r, s = (positions[i] for i in ids)
        n1, n2 = np.cross(p - q, r - q), np.cross(r - q, s - r)
        phi = math.acos(
            float(
                np.clip(np.dot(n1, n2) / np.linalg.norm(n1) / np.linalg.norm(n2), -1, 1)
            )
        )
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
        a.data,
        a.parameters,
        lammps,
        direct_ewald=True,
        ewald_accuracy=1e-10,
        coulomb_table=False,
    )
    error = abs(sum(energies) - float(actual[2]))
    if not energies or error > 1e-8:
        raise ValueError(f"Independent source torsion energy mismatch: {error}")
    return {
        "dihedrals": len(energies),
        "source_energy_kcal_mol": sum(energies),
        "absolute_error_kcal_mol": error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install("opls-polymer-v9", field)
    lammps, packmol = (
        os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        os.environ["ISLAND_PACKMOL"],
    )
    result = {"physical_validation": "not_established", "checks": []}

    def record(name, callback):
        try:
            r = {"name": name, "passed": True, "result": callback()}
        except Exception as exc:  # noqa: BLE001 - preserve failed native checks
            r = {"name": name, "passed": False, "error": str(exc)}
        result["checks"].append(r)
        (args.out / "checks.json").write_text(json.dumps(result, indent=2) + "\n")
        print(name, r["passed"], flush=True)

    record(
        "source_ring_torsion",
        lambda: source_ring_energy(field, args.out / "source-ring", lammps),
    )
    record(
        "force_gradient_and_permutation",
        lambda: numerical_check(
            monomer("c1ccncc1", 173),
            "opls",
            field,
            args.out / "numerical",
            lammps,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        ),
    )
    recipe = json.loads(
        Path("examples/validation/pyridine_pe_smoke_j122.json").read_text()
    )

    def md():
        first = run_recipe(recipe, args.out / "md", lammps=lammps, packmol=packmol)
        resumed = run_recipe(recipe, args.out / "md", lammps=lammps, packmol=packmol)
        if first != resumed or first["status"] != "completed":
            raise ValueError("Short MD or resume failed")
        return {
            "result": first,
            "resume_identical": True,
            "purpose": "150 fs execution smoke, not equilibrium or properties",
        }

    record("short_polymer_solvent_recipe", md)
    if not all(c["passed"] for c in result["checks"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
