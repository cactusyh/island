"""Explicit, closed-domain Black2017 PFPE Model #3 assignment and LAMMPS export.

Uses the SI tables as the numerical authority, author XML for unit/function
crosschecks. No inference from general OPLS parameters and no charge repair.
"""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product
from math import fsum
from pathlib import Path

from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields._emc_graph_input import graph_input
from island.forcefields.oplsaa import pfpe_parameters as p


@dataclass(frozen=True)
class PFPEAssignment:
    field: str
    field_sha256: dict
    data: str
    parameters: str
    site_groups: dict
    added_hydrogen_ids: tuple
    coordinate_source: str
    charge_method: str
    provenance: dict

    @property
    def site_to_atom_id(self):
        return {s: i for i, group in self.site_groups.items() for s in group}


def sources():
    """Pin both parameter facts and assignment/serialization implementation."""
    return {
        f.name: sha256(f.read_bytes()).hexdigest()
        for f in (Path(__file__), Path(p.__file__))
    }


def atom_types(mol):
    """Fully explicit-H acyclic PFPE; only the SI's CH2OH terminal motif adds H."""
    if any(
        a.GetFormalCharge()
        or a.GetIsAromatic()
        or a.IsInRing()
        or a.GetNumRadicalElectrons()
        or a.GetIsotope()
        for a in mol.GetAtoms()
    ) or any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()):
        raise ForceFieldError("PFPE requires neutral, acyclic, single-bond SI domains")
    typed = {}
    zdol = Chem.MolFromSmarts("[O;X2]([H])[C;X4]([H])([H])[C;X4]([F])([F])[O;X2]")
    for match in mol.GetSubstructMatches(zdol, maxMatches=mol.GetNumAtoms()):
        for i, name in zip(
            match[:8],
            (
                "zdol_OH",
                "zdol_HO",
                "zdol_CH2",
                "zdol_CH",
                "zdol_CH",
                "zdol_CF2",
                "zdol_F",
                "zdol_F",
            ),
            strict=True,
        ):
            if i in typed and typed[i] != name:
                raise ForceFieldError("Ambiguous overlapping Zdol end groups")
            typed[i] = name
    carbon = {
        (3, 1, 0): "OCF3",
        (3, 0, 1): "RCF3",
        (2, 2, 0): "OCF2O",
        (2, 1, 1): "OCF2R",
        (2, 0, 2): "RCF2R",
        (1, 1, 2): "OCFR2",
    }
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        if i in typed:
            continue
        neighbors = Counter(a.GetSymbol() for a in atom.GetNeighbors())
        name = None
        if atom.GetSymbol() == "C" and atom.GetDegree() == 4:
            name = carbon.get((neighbors["F"], neighbors["O"], neighbors["C"]))
        elif atom.GetSymbol() == "O" and neighbors == {"C": 2}:
            name = "ether_O"
        elif atom.GetSymbol() == "F" and neighbors == {"C": 1}:
            name = "F"
        if name is None:
            raise ForceFieldError(
                f"Unsupported PFPE atom environment at atom {i}: {neighbors}"
            )
        typed[i] = name
    for component in Chem.GetMolFrags(mol):
        if not any(typed[i] == "ether_O" for i in component):
            raise ForceFieldError(
                "Each PFPE component must contain a perfluoroether group"
            )
        charge = fsum(p.ATOMS[typed[i]][2] for i in component)
        if abs(charge) > 1e-10:
            raise ForceFieldError(f"PFPE component has nonzero source charge: {charge}")
    return [typed[i] for i in range(mol.GetNumAtoms())]


def interaction_inventory(mol, types):
    """Enumerate every bond, angle and proper once; unmatched terms are fatal."""
    neighbors = {
        a.GetIdx(): [n.GetIdx() for n in a.GetNeighbors()] for a in mol.GetAtoms()
    }
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    angles = [(i, j, k) for j, nn in neighbors.items() for i, k in combinations(nn, 2)]
    torsions = [
        (i, j, k, l)
        for j, k in bonds
        for i, l in product(neighbors[j], neighbors[k])
        if i != k and l != j and i != l
    ]
    inventory = {}
    missing = []
    for label, paths, table in (
        ("bond", bonds, p.BONDS),
        ("angle", angles, p.ANGLES),
        ("dihedral", torsions, p.TORSIONS),
    ):
        rows = []
        for path in paths:
            key = "-".join(p.ATOMS[types[i]][3] for i in path)
            reverse = "-".join(reversed(key.split("-")))
            if key not in table:
                if reverse in table:
                    key, path = reverse, path[::-1]
                else:
                    missing.append(f"{label} {key} at atoms {path}")
                    continue
            rows.append((key, path))
        inventory[label] = rows
    if missing:
        raise ForceFieldError("Missing PFPE source terms: " + "; ".join(missing))
    return inventory


def assign_pfpe(graph, *, seed=2026):
    """Assign a complete finite graph, retaining coordinates, caps and site IDs.

    Export has no coefficient sections: read_data first, include parameters
    second, then kspace_style pppm 1e-6 for periodic MD (LAMMPS real/full).
    """
    source = graph_input(graph, seed)
    mol = source.mol
    types = atom_types(mol)
    inventory = interaction_inventory(mol, types)
    type_ids = {name: n for n, name in enumerate(sorted(set(types)), 1)}
    term_ids = {
        label: {key: i for i, key in enumerate(sorted({k for k, _ in rows}), 1)}
        for label, rows in inventory.items()
    }
    data = [f"ISLAND {p.MODEL}", "", f"{len(types)} atoms"]
    data += [f"{len(rows)} {label}s" for label, rows in inventory.items()]
    data += ["0 impropers", "", f"{len(type_ids)} atom types"]
    data += [f"{len(ids)} {label} types" for label, ids in term_ids.items()]
    data += ["0 improper types", ""]
    for axis, (lo, hi) in zip("xyz", source.bounds, strict=True):
        data.append(f"{lo:.16g} {hi:.16g} {axis}lo {axis}hi")
    data += ["", "Masses", ""]
    for name, i in type_ids.items():
        data.append(f"{i} {p.MASSES[p.ATOMS[name][4]]:.16g} # {name}")
    data += ["", "Atoms", ""]
    components = {a: n for n, ids in enumerate(Chem.GetMolFrags(mol), 1) for a in ids}
    for i, (name, xyz) in enumerate(zip(types, source.xyz, strict=True)):
        data.append(
            f"{i + 1} {components[i]} {type_ids[name]} {p.ATOMS[name][2]:.16g} "
            + " ".join(f"{x:.16g}" for x in xyz)
        )
    for label, rows in inventory.items():
        if rows:
            data += ["", label.capitalize() + "s", ""]
            data += [
                f"{i} {term_ids[label][key]} " + " ".join(str(j + 1) for j in path)
                for i, (key, path) in enumerate(rows, 1)
            ]
    params = [
        "pair_style lj/cut/coul/long 12.0",
        "pair_modify mix geometric shift yes tail no",
        "special_bonds lj/coul 0 0 0.5",
        "bond_style harmonic",
        "angle_style harmonic",
        "dihedral_style fourier",
    ]
    for name, i in type_ids.items():
        eps, sigma = p.ATOMS[name][:2]
        params.append(f"pair_coeff {i} {i} {eps:.16g} {sigma:.16g}")
    for label, table in (("bond", p.BONDS), ("angle", p.ANGLES)):
        for key, i in term_ids[label].items():
            params.append(
                f"{label}_coeff {i} " + " ".join(f"{v:.16g}" for v in table[key])
            )
    for key, i in term_ids["dihedral"].items():
        params.append(
            f"dihedral_coeff {i} 5 "
            + " ".join(
                f"{k:.16g} {n} {phase:.16g}" for k, n, phase in p.fourier_terms(key)
            )
        )
    return PFPEAssignment(
        p.MODEL,
        sources(),
        "\n".join(data) + "\n",
        "\n".join(params) + "\n",
        {i + 1: (s,) for i, s in enumerate(source.sites)},
        source.generated,
        source.coordinate_source,
        "Black2017 SI S5/S6 fixed charges",
        {
            "doi": "10.1021/acs.jpcb.7b00891",
            "tables": ["S3", "S4", "S5", "S6"],
            "paper_sha256": p.PAPER_SHA256,
            "si_sha256": p.SI_SHA256,
            "author_revision": p.AUTHOR_REVISION,
            "atom_types": types,
            "interaction_counts": {k: len(v) for k, v in inventory.items()},
            "interaction_source_keys": {k: sorted(v) for k, v in term_ids.items()},
            "impropers": "none in source model",
            "lj_cutoff_A": 12.0,
            "lj14_scale": 0.5,
            "coulomb14_scale": 0.5,
            "physical_validation": "not established by assignment",
            "zdol_generic_S3_rows": ["C-C => CF-CH", "O-CF-C => O-CF-CH"],
        },
    )
