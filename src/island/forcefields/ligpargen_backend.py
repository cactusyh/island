"""Explicit local LigParGen/BOSS execution and validated native LAMMPS import.

CM1A(-LBCC) is a separate model from EMC's increment charges. No coefficients
or charges are inferred, repaired or mixed by this adapter.
"""

import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields._emc_graph_input import graph_input

SECTIONS = (
    "Masses",
    "Pair Coeffs",
    "Bond Coeffs",
    "Angle Coeffs",
    "Dihedral Coeffs",
    "Improper Coeffs",
    "Atoms",
    "Bonds",
    "Angles",
    "Dihedrals",
    "Impropers",
)
STYLES = "pair_style lj/cut/coul/long 9.5 9.5\nbond_style harmonic\nangle_style harmonic\ndihedral_style opls\nimproper_style cvff\npair_modify mix geometric tail yes\nspecial_bonds lj/coul 0 0 0.5\n"


@dataclass(frozen=True)
class LigParGenAssignment:
    field: str
    field_sha256: dict
    data: str
    parameters: str
    site_groups: dict
    added_hydrogen_ids: tuple
    coordinate_source: str
    charge_method: str
    provenance: dict
    model: dict | None = None

    @property
    def site_to_atom_id(self):
        return {s: i for i, group in self.site_groups.items() for s in group}


def sections(text):
    blocks = {}
    current = None
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if line in SECTIONS:
            if line in blocks:
                raise ForceFieldError("Duplicate LAMMPS section: " + line)
            current = line
            blocks[current] = []
        elif current is not None:
            if not re.match(r"^\d+\s", line):
                raise ForceFieldError("Unsupported native data section or row: " + line)
            blocks[current].append(line.split())
    return blocks


def _canon(sites):
    return min(tuple(sites), tuple(reversed(sites)))


def import_ligpargen(data, mol, *, source_sha256, charge_method, sites=None):
    """Import a source-ordered explicit-H graph; the caller must supply its mapping.

    The raw data, charge protocol and trusted graph are all required. This is
    not a topology inference API for arbitrary unlabelled LAMMPS files.
    """
    if charge_method not in ("CM1A", "CM1A-LBCC"):
        raise ValueError("Explicit CM1A or CM1A-LBCC required")
    if (
        not re.fullmatch("[0-9a-f]{64}", source_sha256)
        or sha256(data.encode()).hexdigest() != source_sha256
    ):
        raise ValueError("Native data hash mismatch")
    if any(
        a.GetAtomicNum() == 0
        or a.GetNumImplicitHs()
        or a.GetNumExplicitHs()
        or a.GetNumRadicalElectrons()
        for a in mol.GetAtoms()
    ):
        raise ValueError("Explicit-H closed-shell graph required")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Import one connected molecule at a time")
    if charge_method == "CM1A-LBCC" and Chem.GetFormalCharge(mol) != 0:
        raise ValueError("LBCC is limited to neutral molecules")
    n = mol.GetNumAtoms()
    sites = tuple(range(n)) if sites is None else tuple(sites)
    if (
        len(sites) != n
        or len(set(sites)) != n
        or any(type(s) is not int for s in sites)
    ):
        raise ValueError("One unique integer source site per atom required")
    blocks = sections(data)
    for section, label in [
        ("Atoms", "atoms"),
        ("Bonds", "bonds"),
        ("Angles", "angles"),
        ("Dihedrals", "dihedrals"),
        ("Impropers", "impropers"),
        ("Masses", "atom types"),
        ("Bond Coeffs", "bond types"),
        ("Angle Coeffs", "angle types"),
        ("Dihedral Coeffs", "dihedral types"),
        ("Improper Coeffs", "improper types"),
    ]:
        matches = re.findall(r"(?m)^\s*(\d+) " + re.escape(label) + r"\s*$", data)
        expected = len(blocks.get(section, []))
        if (
            len(matches) > 1
            or (matches and int(matches[0]) != expected)
            or (expected and not matches)
        ):
            raise ForceFieldError("Native header count mismatch: " + label)
    for name in ("Masses", "Pair Coeffs", "Atoms"):
        if name not in blocks:
            raise ForceFieldError("Missing " + name)
    tables = {}
    for name, rows in blocks.items():
        ids = [int(r[0]) for r in rows]
        if len(ids) != len(set(ids)) or set(ids) != set(range(1, len(ids) + 1)):
            raise ForceFieldError("Noncontiguous or duplicate IDs: " + name)
        if any(not math.isfinite(float(v)) for r in rows for v in r):
            raise ForceFieldError("Nonfinite coefficient or coordinate")
        tables[name] = {int(r[0]): r[1:] for r in rows}
    atoms = tables["Atoms"]
    masses = tables["Masses"]
    pairs = tables["Pair Coeffs"]
    if len(atoms) != n:
        raise ForceFieldError("Source graph atom count mismatch")
    for i, a in enumerate(mol.GetAtoms(), 1):
        r = atoms[i]
        if len(r) != 6 or int(r[0]) != 1:
            raise ForceFieldError("Expected single-molecule full atom style")
        t = int(r[1])
        if (
            t not in masses
            or t not in pairs
            or len(masses[t]) != 1
            or len(pairs[t]) != 2
        ):
            raise ForceFieldError("Missing native mass or pair coefficient")
        if abs(float(masses[t][0]) - a.GetMass()) > 0.02:
            raise ForceFieldError("Element/mass or source atom mapping mismatch")
        if float(pairs[t][0]) < 0 or float(pairs[t][1]) < 0:
            raise ForceFieldError("Negative LJ coefficient")
    if abs(sum(float(r[2]) for r in atoms.values()) - Chem.GetFormalCharge(mol)) > 1e-4:
        raise ForceFieldError("Native charges disagree with formal charge")
    neighbors = {
        a.GetIdx() + 1: {b.GetIdx() + 1 for b in a.GetNeighbors()}
        for a in mol.GetAtoms()
    }
    expected = {
        "Bonds": {_canon((a, b)) for a in neighbors for b in neighbors[a]},
        "Angles": {
            _canon((a, b, c))
            for b in neighbors
            for a, c in combinations(sorted(neighbors[b]), 2)
        },
        "Dihedrals": {
            _canon((a, b, c, d))
            for b in neighbors
            for c in neighbors[b]
            for a, d in product(neighbors[b] - {c}, neighbors[c] - {b})
            if a != d
        },
    }
    specifications = {
        "Bonds": ("Bond Coeffs", 2, 2),
        "Angles": ("Angle Coeffs", 3, 2),
        "Dihedrals": ("Dihedral Coeffs", 4, 4),
        "Impropers": ("Improper Coeffs", 4, 3),
    }
    improper_centers = set()
    for section, (coef, arity, width) in specifications.items():
        seen = set()
        for row in tables.get(section, {}).values():
            if len(row) != arity + 1:
                raise ForceFieldError("Interaction arity mismatch")
            t = int(row[0])
            ids = tuple(map(int, row[1:]))
            if len(set(ids)) != arity or not set(ids) <= set(atoms):
                raise ForceFieldError("Invalid interaction sites")
            if t not in tables.get(coef, {}) or len(tables[coef][t]) != width:
                raise ForceFieldError("Missing native " + coef)
            if section == "Impropers":
                center = ids[1]
                if (
                    set(ids) - {center} != neighbors[center]
                    or center in improper_centers
                ):
                    raise ForceFieldError("Invalid/duplicate improper center")
                improper_centers.add(center)
                k, d, m = map(float, tables[coef][t])
                if k < 0 or d not in (-1, 1) or m != 2:
                    raise ForceFieldError(
                        "Unsupported LigParGen CVFF improper convention"
                    )
            else:
                key = _canon(ids)
                if key in seen:
                    raise ForceFieldError("Duplicate native interaction")
                seen.add(key)
        if section in expected and seen != expected[section]:
            raise ForceFieldError(
                "Native " + section + " do not cover the input topology"
            )
    required_improper = {
        a.GetIdx() + 1
        for a in mol.GetAtoms()
        if a.GetDegree() == 3 and a.GetHybridization() == Chem.HybridizationType.SP2
    }
    if not required_improper <= improper_centers:
        raise ForceFieldError("Missing planar-center improper")
    # Move native coefficient sections to an include file so read_data remains
    # compatible with island's existing simulation entry. Preserve all values.
    commands = [STYLES]
    for name, command in [
        ("Masses", "mass"),
        ("Pair Coeffs", "pair_coeff"),
        ("Bond Coeffs", "bond_coeff"),
        ("Angle Coeffs", "angle_coeff"),
        ("Dihedral Coeffs", "dihedral_coeff"),
        ("Improper Coeffs", "improper_coeff"),
    ]:
        for row in blocks.get(name, []):
            ids = [row[0], row[0]] if command == "pair_coeff" else [row[0]]
            commands.append(" ".join([command, *ids, *row[1:]]))
    pre = data.split("\nMasses\n")[0].rstrip()
    if pre == data.rstrip():
        raise ForceFieldError("Expected native Masses section layout")
    out = [pre]
    for name in ("Atoms", "Bonds", "Angles", "Dihedrals", "Impropers"):
        if blocks.get(name):
            out.extend(["", name, "", *[" ".join(r) for r in blocks[name]], ""])
    return LigParGenAssignment(
        "opls-aa-ligpargen",
        {"native_lammps": source_sha256},
        "\n".join(out) + "\n",
        "\n".join(commands) + "\n",
        {i + 1: (s,) for i, s in enumerate(sites)},
        (),
        "native_ligpargen",
        charge_method,
        {
            "native_sha256": source_sha256,
            "validated": "graph_completeness_and_native_values",
            "physical_validation": False,
            "provider_charge_rounding": "LigParGen may adjust its last atom to an integer net charge; island performs no correction",
        },
    )


def backend_status(boss_dir, ligpargen_root):
    """Read-only dependency and source checks; never download/accept a BOSS license."""
    boss = Path(boss_dir).resolve()
    root = Path(ligpargen_root).resolve()
    missing = []
    hashes = {}
    for name, path in [
        ("boss", boss / "BOSS"),
        ("oplsaa.par", boss / "oplsaa.par"),
        ("oplsaa.sb", boss / "oplsaa.sb"),
        ("ligpargen", root / "ligpargen/ligpargen.py"),
    ]:
        if not path.is_file():
            missing.append(str(path))
        else:
            hashes[name] = sha256(path.read_bytes()).hexdigest()
    for name in ("csh", "obabel"):
        value = shutil.which(name)
        if value is None:
            missing.append(name)
        else:
            hashes[name] = sha256(Path(value).read_bytes()).hexdigest()
    # Bind all executable Python source, not just the launcher.
    if root.is_dir():
        hashes["ligpargen_source"] = sha256(
            "".join(
                str(p.relative_to(root)) + sha256(p.read_bytes()).hexdigest()
                for p in sorted((root / "ligpargen").rglob("*.py"))
            ).encode()
        ).hexdigest()
    return {
        "ready": not missing,
        "missing": missing,
        "source_sha256": hashes,
        "boss_dir": str(boss),
        "ligpargen_root": str(root),
    }


def assign_ligpargen(
    graph, directory, *, boss_dir, ligpargen_root, charge_method, seed=2026, timeout=300
):
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("Positive finite timeout required")
    status = backend_status(boss_dir, ligpargen_root)
    if not status["ready"]:
        raise ForceFieldError(
            "LigParGen dependencies unavailable: " + ", ".join(status["missing"])
        )
    source = graph_input(graph, seed)
    if len(Chem.GetMolFrags(source.mol)) != 1:
        raise ForceFieldError("Parameterize each finite connected component separately")
    if charge_method not in ("CM1A", "CM1A-LBCC"):
        raise ValueError("Explicit charge method required")
    if any(a.GetIsotope() for a in source.mol.GetAtoms()):
        raise ValueError("Isotope transfer not qualified for LigParGen")
    if charge_method == "CM1A-LBCC" and Chem.GetFormalCharge(source.mol) != 0:
        raise ValueError("LBCC requires a neutral molecule")
    out = Path(directory).resolve()
    out.mkdir(parents=True, exist_ok=False)
    conf = Chem.Conformer(source.mol.GetNumAtoms())
    for i, pos in enumerate(source.xyz):
        conf.SetAtomPosition(i, pos)
    source.mol.RemoveAllConformers()
    source.mol.AddConformer(conf)
    Chem.MolToMolFile(source.mol, str(out / "input.mol"))
    request = {
        **status,
        "charge_method": charge_method,
        "input_sha256": sha256((out / "input.mol").read_bytes()).hexdigest(),
        "site_ids": source.sites,
        "input_formal_charge": Chem.GetFormalCharge(source.mol),
        "seed": seed,
    }
    (out / "request.json").write_text(json.dumps(request, indent=2) + "\n")
    child = "from ligpargen.ligpargen import LigParGen; from ligpargen.inout import lammps; import sys; a=LigParGen(ifile=sys.argv[1],molname='molecule',workdir=sys.argv[2],chargeAlgorithm=sys.argv[3],numberOfOptimizations=0,debug=True); lammps.write(a.moleculeA,'molecule',sys.argv[2])"
    env = {
        **os.environ,
        "BOSSdir": status["boss_dir"],
        "PYTHONPATH": status["ligpargen_root"]
        + os.pathsep
        + os.environ.get("PYTHONPATH", ""),
    }
    with (out / "backend.log").open("w") as log:
        proc = subprocess.Popen(
            [
                sys.executable,
                "-c",
                child,
                str(out / "input.mol"),
                str(out),
                charge_method,
            ],
            stdout=log,
            stderr=subprocess.STDOUT,
            cwd=out,
            env=env,
            start_new_session=True,
        )
        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            raise ForceFieldError("LigParGen backend timed out") from None
    if proc.returncode:
        raise ForceFieldError("LigParGen failed; inspect " + str(out / "backend.log"))
    native = out / "molecule.lammps.lmp"
    if not native.is_file():
        raise ForceFieldError("LigParGen returned no native LAMMPS file")
    if backend_status(boss_dir, ligpargen_root) != status:
        raise ForceFieldError("Backend sources changed during assignment")
    data = native.read_text()
    result = import_ligpargen(
        data,
        source.mol,
        source_sha256=sha256(data.encode()).hexdigest(),
        charge_method=charge_method,
        sites=source.sites,
    )
    # BOSS may translate the entire molecule; relative coordinates and graph
    # order must still agree. Restore the exact requested geometry and cell.
    blocks = sections(result.data)
    xyz = np.array([list(map(float, row[4:7])) for row in blocks["Atoms"]])
    if not np.allclose(xyz - xyz[0], source.xyz - source.xyz[0], atol=3e-4, rtol=0):
        raise ForceFieldError("LigParGen changed geometry or atom order")
    adjusted = result.data
    for row, position in zip(blocks["Atoms"], source.xyz, strict=True):
        old = " ".join(row)
        row[4:7] = [format(float(x), ".15g") for x in position]
        adjusted = adjusted.replace(old, " ".join(row))
    for axis, (lo, hi) in zip("xyz", source.bounds, strict=True):
        adjusted = re.sub(
            r"(?m)^.* " + axis + "lo " + axis + "hi$",
            f"{lo:.15g} {hi:.15g} {axis}lo {axis}hi",
            adjusted,
        )
    from dataclasses import asdict, replace

    result = replace(
        result,
        data=adjusted,
        field_sha256=status["source_sha256"],
        added_hydrogen_ids=source.generated,
        coordinate_source=source.coordinate_source,
        provenance={**result.provenance, "backend": request},
    )
    (out / "assignment.json").write_text(json.dumps(asdict(result), indent=2) + "\n")
    return result


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smiles", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--boss-dir", type=Path, required=True)
    parser.add_argument("--ligpargen-root", type=Path, required=True)
    parser.add_argument("--charge-method", choices=("CM1A", "CM1A-LBCC"), required=True)
    parser.add_argument("--timeout", type=float, default=300)
    args = parser.parse_args()
    mol = Chem.MolFromSmiles(args.smiles)
    if mol is None:
        parser.error("Invalid molecular SMILES")
    assign_ligpargen(
        mol,
        args.out,
        boss_dir=args.boss_dir,
        ligpargen_root=args.ligpargen_root,
        charge_method=args.charge_method,
        timeout=args.timeout,
    )


if __name__ == "__main__":
    main()
