"""Reconstruct COD 2221069 and run three 293 K orthorhombic NPT replicas."""

import argparse
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.analysis.equilibration import EquilibrationPolicy, series
from island.epoxy.dynamics import invoke
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install

SMILES = "O=C1N(c2ccccc2)C(=O)c2ccccc21"
PROFILE = "opls-imide-fit-v1"
CIF_SHA = "b859b8d7777972b6ad79c6950ec750d7e1044cd4f29659d70d05fcf4a4419fd2"


def unit_cell(cif):
    import gemmi

    if sha256(cif.read_bytes()).hexdigest() != CIF_SHA:
        raise ValueError("Expected experimental structure COD 2221069")
    block = gemmi.cif.read_file(str(cif)).sole_block()
    crystal = gemmi.make_small_structure_from_block(block)
    cell = crystal.cell
    sides = np.array([cell.a, cell.b, cell.c])
    all_sites = crystal.get_all_unit_cell_sites()
    frac = np.array([list(s.fract) for s in all_sites]) % 1
    elements = [s.element.name for s in all_sites]
    template = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    query = Chem.RWMol()
    for a in template.GetAtoms():
        query.AddAtom(Chem.Atom(a.GetSymbol()))
    for b in template.GetBonds():
        query.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    edges = {i: [] for i in range(len(elements))}
    table = Chem.GetPeriodicTable()
    for i, element in enumerate(elements):
        for j in range(i):
            delta = frac[i] - frac[j]
            delta = (delta - np.rint(delta)) * sides
            if np.linalg.norm(delta) < 1.22 * (
                table.GetRcovalent(element) + table.GetRcovalent(elements[j])
            ):
                edges[j].append((i, delta))
                edges[i].append((j, -delta))
    unseen = set(edges)
    mol = None
    while unseen:
        start = min(unseen)
        xyz = {start: frac[start] * sides}
        queue = [start]
        for i in queue:
            for j, delta in edges[i]:
                if j not in xyz:
                    xyz[j] = xyz[i] + delta
                    queue.append(j)
                elif not np.allclose(xyz[j], xyz[i] + delta, atol=1e-6):
                    raise ValueError(
                        "Crystal molecule does not unwrap to a finite graph"
                    )
        unseen.difference_update(queue)
        frag = Chem.RWMol()
        for i in queue:
            frag.AddAtom(Chem.Atom(elements[i]))
        for i in queue:
            for j, _ in edges[i]:
                if j > i:
                    frag.AddBond(queue.index(i), queue.index(j), Chem.BondType.SINGLE)
        match = frag.GetSubstructMatch(query)
        if (
            len(match) != len(queue)
            or len(match) != template.GetNumAtoms()
            or frag.GetNumBonds() != query.GetNumBonds()
        ):
            raise ValueError("Crystal molecule differs from N-phenylphthalimide")
        m = Chem.Mol(template)
        conf = Chem.Conformer(len(match))
        for i, j in enumerate(match):
            conf.SetAtomPosition(i, xyz[queue[j]])
        m.AddConformer(conf)
        mol = m if mol is None else Chem.CombineMols(mol, m)
    if len(Chem.GetMolFrags(mol)) != 4 or mol.GetNumAtoms() != 104:
        raise ValueError("Unexpected crystal composition")
    return mol, sides


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install(PROFILE, field)
    mol, sides = unit_cell(args.cif)
    obj = assign_polymer_parameters(mol, "opls", field_dir=field)
    data = obj.data
    for axis, length in zip("xyz", sides):
        data, n = re.subn(
            rf"(?m)^.* {axis}lo {axis}hi$", f"0 {length} {axis}lo {axis}hi", data
        )
        if n != 1:
            raise ValueError("Missing box")
    (args.out / "unit.data").write_text(data)
    (args.out / "system.params").write_text(obj.parameters)

    def run(seed):
        out = args.out / str(seed)
        out.mkdir()
        (out / "crystal.in").write_text(f"""units real
atom_style full
boundary p p p
read_data ../unit.data
replicate 4 1 3
include ../system.params
kspace_style pppm 1e-5
thermo 250
thermo_style custom step temp pe press density lx ly lz
minimize 1e-6 1e-4 2000 10000
timestep 1
velocity all create 293 {seed} mom yes rot yes dist gaussian
fix heat all nvt temp 293 293 100
run 3000
unfix heat
fix bath all npt temp 293 293 100 aniso 1.0 1.0 1000
run 10000
variable rho equal density
variable sx equal lx
variable sy equal ly
variable sz equal lz
fix sample all ave/time 100 1 100 v_rho v_sx v_sy v_sz file production.dat
run 20000
write_data final.data nocoeff
""")
        invoke(
            os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            ["-in", "crystal.in"],
            out,
            "screen.log",
        )
        obs = np.loadtxt(out / "production.dat")
        if len(obs) < 200 or not np.isfinite(obs).all():
            raise ValueError("Incomplete NPT output")
        return {
            "seed": seed,
            "frames": len(obs),
            "mean": obs[:, 1:].mean(0).tolist(),
            "diagnostics": {
                key: series(obs[:, i], EquilibrationPolicy())
                for i, key in enumerate(("density", "lx", "ly", "lz"), 1)
            },
            "density_blocks": [float(np.mean(x)) for x in np.array_split(obs[:, 1], 5)],
        }

    with ThreadPoolExecutor(3) as pool:
        results = list(pool.map(run, [173, 719, 1279]))
    densities = np.array([r["mean"][0] for r in results])
    axes = np.array([r["mean"][1:] for r in results]) / np.array([4, 1, 3])
    reference = 1.399
    summary = {
        "cif_sha256": CIF_SHA,
        "doi": "10.1107/S1600536809006746",
        "temperature_K": 293,
        "assumed_pressure_atm": 1,
        "experimental_cell_A": sides.tolist(),
        "experimental_density_g_cm3": reference,
        "replicas": results,
        "density_mean": float(densities.mean()),
        "replica_SE": float(densities.std(ddof=1) / np.sqrt(len(densities))),
        "density_relative_error": float(densities.mean() / reference - 1),
        "mean_cell_A": axes.mean(0).tolist(),
        "relative_axis_errors": (axes.mean(0) / sides - 1).tolist(),
        "field_sha256": obj.field_sha256,
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
