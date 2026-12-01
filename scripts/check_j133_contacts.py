"""Compare whole-molecule gas-phase pair energies on fixed aryl-Br/oxygen probes."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from island.epoxy.chemistry import monomer
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.emc_graph import _section


def unit(v):
    return v / np.linalg.norm(v)


def sites(mol, field):
    a = assign_emc_graph(mol, "opls", field_dir=field)
    pair = {}
    for line in a.parameters.splitlines():
        cols = line.split()
        if cols[:1] == ["pair_coeff"]:
            if cols[1] != cols[2]:
                raise ValueError("Expected only diagonal LJ coefficients")
            pair[int(cols[1])] = [float(cols[3]), float(cols[4])]
    rows = {
        int(s[0]): s for s in map(str.split, _section(a.data, "Atoms").splitlines())
    }
    values = []
    for site in range(mol.GetNumAtoms()):
        row = rows[a.site_to_atom_id[site]]
        values.append([float(row[3]), *pair[int(row[2])]])
    if abs(sum(r[0] for r in values)) > 1e-6:
        raise ValueError("Charged monomer")
    return np.array(values)


def check(acceptor, angle, out, field):
    import psi4

    donor = monomer("COc1ccc(Br)cc1", 173)
    base = monomer(acceptor, 719)
    br = next(a for a in donor.GetAtoms() if a.GetAtomicNum() == 35)
    ipso = br.GetNeighbors()[0]
    oxy = next(a for a in base.GetAtoms() if a.GetAtomicNum() == 8)
    x = donor.GetConformer().GetPositions()
    x -= x[br.GetIdx()].copy()
    axis = unit(-x[ipso.GetIdx()])
    neighbor = next(a for a in ipso.GetNeighbors() if a.GetIsAromatic())
    normal = unit(np.cross(axis, x[neighbor.GetIdx()]))
    direction = Rotation.from_rotvec(normal * np.deg2rad(180 - angle)).apply(axis)
    y = base.GetConformer().GetPositions()
    y -= y[oxy.GetIdx()].copy()
    inside = unit(sum(unit(y[a.GetIdx()]) for a in oxy.GetNeighbors()))
    rot, _ = Rotation.align_vectors([direction], [inside])
    y = rot.apply(y) + 3.4 * direction
    a, b = sites(donor, field), sites(base, field)
    r = np.linalg.norm(x[:, None] - y, axis=2)
    eps = np.sqrt(a[:, None, 1] * b[:, 1])
    sr6 = (np.sqrt(a[:, None, 2] * b[:, 2]) / r) ** 6
    lj = np.sum(4 * eps * sr6 * (sr6 - 1))
    coul = np.sum(332.06371 * a[:, None, 0] * b[:, 0] / r)

    def xyz(mol, positions):
        return "\n".join(
            f"{atom.GetSymbol()} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}"
            for atom, p in zip(mol.GetAtoms(), positions, strict=True)
        )

    geom = f"0 1\n{xyz(donor, x)}\n--\n0 1\n{xyz(base, y)}\nunits angstrom\nsymmetry c1\nno_com\nno_reorient"
    out.mkdir(parents=True, exist_ok=False)
    (out / "geometry.txt").write_text(geom + "\n")
    psi4.set_num_threads(1)
    psi4.set_memory("1400 MB")
    psi4.set_output_file(str(out / "psi4.log"), False)
    method = "sapt0/jun-cc-pvdz"
    energy = psi4.energy(method, molecule=psi4.geometry(geom))
    (out / "result.json").write_text(
        json.dumps(
            {
                "donor": "COc1ccc(Br)cc1",
                "acceptor": acceptor,
                "Br_O_A": 3.4,
                "C_Br_O_degrees": angle,
                "method": method,
                "psi4": psi4.__version__,
                "reference_kcal_mol": energy * psi4.constants.hartree2kcalmol,
                "opls_LJ": lj,
                "opls_coulomb": coul,
                "opls_total_kcal_mol": lj + coul,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("field", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("acceptor", choices=["CC(=O)C", "COC"])
    p.add_argument("angle", type=int, choices=[150, 180])
    a = p.parse_args()
    check(a.acceptor, a.angle, a.out, a.field)
