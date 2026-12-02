"""Reproduce PFPE source, LAMMPS energy/force and periodic short-MD checks.

Run with --author-source pointing at forcefield_perfluoroethers tag 1.0.1.
Source mol2 charges are ignored (they are not the final Model #3 charges).
"""

import argparse
import json
import xml.etree.ElementTree as ET
from hashlib import sha256
from itertools import combinations
from math import cos, pi, sqrt
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.epoxy.dynamics import invoke
from island.forcefields.oplsaa import pfpe_parameters as p
from island.forcefields.pfpe import assign_pfpe, atom_types, interaction_inventory
from island.workflows.recipe_config import RecipeMD
from island.workflows.recipe_md import run_segment


def author_molecule(path, xml):
    elements = {r.attrib["name"]: r.attrib["element"] for r in xml.find("AtomTypes")}
    sections = path.read_text().split("@<TRIPOS>")
    atoms = next(s for s in sections if s.startswith("ATOM\n")).splitlines()[1:]
    bonds = next(s for s in sections if s.startswith("BOND\n")).splitlines()[1:]
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    expected_types = []
    for line in atoms:
        row = line.split()
        mol.AddAtom(Chem.Atom(elements[row[5]]))
        conf.SetAtomPosition(int(row[0]) - 1, list(map(float, row[2:5])))
        expected_types.append(row[5])
    for line in bonds:
        row = line.split()
        assert row[3] == "1"
        mol.AddBond(int(row[1]) - 1, int(row[2]) - 1, Chem.BondType.SINGLE)
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    conf.Set3D(True)
    mol.AddConformer(conf)
    return mol, expected_types


def si_energy(mol, xyz):
    """Direct SI S2–S6, independently of the LAMMPS coefficient conversion."""
    types = atom_types(mol)
    inventory = interaction_inventory(mol, types)
    e = {"bond": 0.0, "angle": 0.0, "dihedral": 0.0, "vdw": 0.0, "coul": 0.0}
    for key, (i, j) in inventory["bond"]:
        k, r0 = p.BONDS[key]
        e["bond"] += k * (np.linalg.norm(xyz[i] - xyz[j]) - r0) ** 2
    for key, (i, j, k) in inventory["angle"]:
        force, theta = p.ANGLES[key]
        a, b = xyz[i] - xyz[j], xyz[k] - xyz[j]
        angle = np.arccos(
            np.clip(np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)
        )
        e["angle"] += force * (angle - theta * pi / 180) ** 2
    for key, (i, j, k, l) in inventory["dihedral"]:
        b = xyz[k] - xyz[j]
        b = b / np.linalg.norm(b)
        v = xyz[i] - xyz[j]
        v = v - np.dot(v, b) * b
        w = xyz[l] - xyz[k]
        w = w - np.dot(w, b) * b
        phi = np.arctan2(np.dot(np.cross(b, v), w), np.dot(v, w))
        values, phases = p.TORSIONS[key]
        e["dihedral"] += values[0] / 2 + sum(
            values[n]
            / 2
            * (1 + (-1) ** (n + 1) * cos(n * phi - phases[n - 1] * pi / 180))
            for n in range(1, 5)
        )
    distance = Chem.GetDistanceMatrix(mol)
    for i, j in combinations(range(len(types)), 2):
        scale = 0 if distance[i, j] < 3 else 0.5 if distance[i, j] == 3 else 1
        if not scale:
            continue
        ei, si, qi = p.ATOMS[types[i]][:3]
        ej, sj, qj = p.ATOMS[types[j]][:3]
        r = np.linalg.norm(xyz[i] - xyz[j])
        eps, sig = sqrt(ei * ej), sqrt(si * sj)
        if r < 12:
            e["vdw"] += (
                scale
                * 4
                * eps
                * (
                    (sig / r) ** 12
                    - (sig / r) ** 6
                    - (sig / 12) ** 12
                    + (sig / 12) ** 6
                )
            )
        e["coul"] += scale * 332.06371 * qi * qj / r
    return e


def numerical(mol, assignment, out, lammps):
    out.mkdir(parents=True)
    (out / "system.data").write_text(assignment.data)
    # Isolated direct Coulomb evaluation, all pairs <100 A. Production uses PPPM.
    (out / "system.params").write_text(
        assignment.parameters.replace(
            "lj/cut/coul/long 12.0", "lj/cut/coul/cut 12.0 100.0"
        )
    )
    (out / "check.in").write_text("""units real
atom_style full
boundary f f f
read_data system.data
include system.params
pair_modify table 0
thermo_style custom step pe ebond eangle edihed evdwl ecoul
run 0
write_dump all custom forces.dump id fx fy fz modify sort id format float %.16g
print "$(ebond:%.16g) $(eangle:%.16g) $(edihed:%.16g) $(evdwl:%.16g) $(ecoul:%.16g)" file energy.txt
""")
    invoke(lammps, ["-in", "check.in"], out, "screen.log")
    observed = np.loadtxt(out / "energy.txt")
    xyz = mol.GetConformer().GetPositions()
    expected = si_energy(mol, xyz)
    error = float(np.max(np.abs(observed - np.array(list(expected.values())))))
    forces = np.loadtxt(out / "forces.dump", skiprows=9)[:, 1:]
    gradient = np.zeros_like(xyz)
    h = 1e-5
    for i, j in np.ndindex(xyz.shape):
        plus, minus = xyz.copy(), xyz.copy()
        plus[i, j] += h
        minus[i, j] -= h
        gradient[i, j] = -(
            sum(si_energy(mol, plus).values()) - sum(si_energy(mol, minus).values())
        ) / (2 * h)
    force_error = float(np.max(np.abs(gradient - forces)))
    assert error < 1e-8, (error, observed, expected)
    assert force_error < 2e-5, force_error
    return {
        "si_components_kcal_mol": expected,
        "lammps_components_kcal_mol": observed.tolist(),
        "max_energy_error_kcal_mol": error,
        "max_force_error_kcal_mol_A": force_error,
    }


def source_checks(xml):
    """Audit every SI row against author XML, retaining its two missing junctions."""
    classes = {"OS": "O", "CT": "CH"}

    def source_key(row, size):
        labels = [
            classes.get(row.attrib["class" + str(i)], row.attrib["class" + str(i)])
            for i in range(1, size + 1)
        ]
        if "OH" in labels:
            labels = [
                "HO" if x == "H" and abs(i - labels.index("OH")) == 1 else x
                for i, x in enumerate(labels)
            ]
        return "-".join(labels)

    for row in xml.find("AtomTypes"):
        assert p.MASSES[row.attrib["element"]] == float(row.attrib["mass"])
    checks = []
    for node, table, size in [
        ("HarmonicBondForce", p.BONDS, 2),
        ("HarmonicAngleForce", p.ANGLES, 3),
        ("PeriodicTorsionForce", p.TORSIONS, 4),
    ]:
        found = set()
        for row in xml.find(node):
            key = source_key(row, size)
            if key not in table:
                key = "-".join(reversed(key.split("-")))
            assert key in table, key
            found.add(key)
            if size == 2:
                reference = [
                    float(row.attrib["k"]) / (2 * 4.184 * 100),
                    float(row.attrib["length"]) * 10,
                ]
                error = np.abs(np.array(table[key]) - reference)
                assert max(error) < 1e-10, (key, error)
            elif size == 3:
                reference = [
                    float(row.attrib["k"]) / (2 * 4.184),
                    float(row.attrib["angle"]) * 180 / pi,
                ]
                error = np.abs(np.array(table[key]) - reference)
                assert error[0] < 1e-4 and error[1] < 0.0003, (key, error)
            else:
                # XML is rounded in kJ/mol and radians. Compare signed energies,
                # including n=0, against exact SI values without sharing exporter.
                v, phase = table[key]
                error = []
                for phi in np.linspace(-pi, pi, 721):
                    source = v[0] / 2 + sum(
                        v[n]
                        / 2
                        * (1 + (-1) ** (n + 1) * cos(n * phi - phase[n - 1] * pi / 180))
                        for n in range(1, 5)
                    )
                    author = sum(
                        float(row.attrib["k" + str(n)])
                        / 4.184
                        * (
                            1
                            + cos(
                                int(row.attrib["periodicity" + str(n)]) * phi
                                - float(row.attrib["phase" + str(n)])
                            )
                        )
                        for n in range(1, 6)
                    )
                    error.append(abs(source - author))
                assert max(error) < 0.00012, (key, max(error))
            checks.append(
                {
                    "kind": node,
                    "key": key,
                    "max_difference_after_unit_conversion": float(max(error)),
                }
            )
        missing = sorted(set(table) - found)
        expected = {
            "HarmonicBondForce": ["CF-CH"],
            "HarmonicAngleForce": ["O-CF-CH"],
            "PeriodicTorsionForce": [],
        }[node]
        assert missing == expected, (node, missing)
    return {
        "checks": checks,
        "xml_missing_SI_generic_rows": {"C-C": "CF-CH", "O-CF-C": "O-CF-CH"},
        "interpretation": "SI generic C expanded only at the explicitly matched Zdol end group; no other inheritance",
        "xml_rounding_preserved_as_comparison_tolerance": True,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--author-source", required=True, type=Path)
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--lammps", required=True)
    args = cli.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    xml = ET.parse(args.author_source / "PFEs.xml").getroot()
    (args.output / "source-checks.json").write_text(
        json.dumps(source_checks(xml), indent=2) + "\n"
    )
    nonbond = {r.attrib["type"]: r.attrib for r in xml.find("NonbondedForce")}
    results = []
    for path in sorted((args.author_source / "test_molecules").glob("*.mol2")):
        mol, expected_types = author_molecule(path, xml)
        assignment = assign_pfpe(mol)
        types = assignment.provenance["atom_types"]
        for name, expected in zip(types, expected_types, strict=True):
            row = nonbond[expected]
            assert np.allclose(
                p.ATOMS[name][:3],
                [
                    float(row["epsilon"]) / 4.184,
                    float(row["sigma"]) * 10,
                    float(row["charge"]),
                ],
                rtol=0,
                atol=1e-10,
            )
        root = args.output / path.stem
        root.mkdir()
        record = {
            "case": path.stem,
            "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
            "atoms": len(types),
            "source_mol2_sha256": sha256(path.read_bytes()).hexdigest(),
            "typing_vs_author": "passed",
            "assignment": "passed",
            "inventory": assignment.provenance["interaction_counts"],
        }
        record["numerical"] = numerical(
            mol, assignment, root / "numerical", args.lammps
        )
        source = root / "assigned"
        source.mkdir()
        (source / "system.data").write_text(assignment.data)
        (source / "system.params").write_text(assignment.parameters)
        mdout = root / "md"
        mdout.mkdir()
        record["short_md"] = run_segment(
            source,
            mdout,
            RecipeMD(timestep_fs=0.1, sample_every=50),
            500,
            "nvt",
            2026,
            args.lammps,
        )
        record["physical_validation"] = "not performed"
        results.append(record)
        (args.output / "results.json").write_text(json.dumps(results, indent=2) + "\n")
        print(
            path.stem,
            "passed",
            record["numerical"]["max_force_error_kcal_mol_A"],
            flush=True,
        )


if __name__ == "__main__":
    main()
