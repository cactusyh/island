"""Determine a local O-Si increment with all other PCFF charges fixed."""

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.epoxy.chemistry import monomer
from island.epoxy.parameters import rows
from island.forcefields import pcff_silyl_ether, pcff_vinyl_siloxane
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from scripts.fit_j126_charges import grid


def fit(out, vinyl=False):
    import psi4

    out.mkdir(parents=True, exist_ok=False)
    field = out / "zero"
    model = pcff_vinyl_siloxane if vinyl else pcff_silyl_ether
    install("pcff-silyl-ether-v1" if vinyl else "pcff-polymer-v2", field)
    for name, transform in [
        ("pcff.frc", lambda s: model.parameters(s, 0)),
        ("pcff_templates.dat", model.typing),
    ]:
        f = field / "cff/pcff" / name
        f.write_text(transform(f.read_text()))
    records = []
    cases = [
        ("CO[Si](C)(C)C", 173, True),
        ("CO[Si](C)(C)C", 719, True),
        ("CCO[Si](C)(C)C", 541, False),
        ("CO[Si](C)(C)O[Si](C)(C)C", 541, False),
    ]
    if vinyl:
        cases = [
            ("C=C[Si](C)(C)O", 173, True),
            ("C=C[Si](C)(C)O", 719, True),
            ("C=C[Si](C)(C)O[Si](C)(C)C", 541, False),
            ("C=C[Si](C)(C)O[SiH](C)C", 541, False),
        ]
    path = "C=C-[Si]" if vinyl else "C-O-[Si]"
    for smiles, seed, train in cases:
        mol = monomer(smiles, seed)
        xyz = mol.GetConformer().GetPositions()
        a = assign_polymer_parameters(mol, "pcff", field_dir=field)
        charges = {int(r[0]): float(r[3]) for r in rows(a.data, "Atoms")}
        fixed = np.array([charges[a.site_to_atom_id[i]] for i in range(len(xyz))])
        site, si = mol.GetSubstructMatches(Chem.MolFromSmarts(path))[0][1:]
        radii = np.array(
            [
                {1: 1.2, 6: 1.7, 8: 1.52, 14: 2.1}[atom.GetAtomicNum()]
                for atom in mol.GetAtoms()
            ]
        )
        points = grid(xyz, radii)
        geom = (
            "0 1\n"
            + "\n".join(
                f"{atom.GetSymbol()} {x:.12f} {y:.12f} {z:.12f}"
                for atom, (x, y, z) in zip(mol.GetAtoms(), xyz, strict=True)
            )
            + "\nunits angstrom\nno_reorient\nno_com\nsymmetry c1"
        )
        psi4.set_num_threads(1)
        psi4.set_output_file(str(out / f"qm-{len(records)}.out"), False)
        psi4.set_options(
            {"scf_type": "df", "e_convergence": 1e-9, "d_convergence": 1e-8}
        )
        energy, wfn = psi4.energy(
            "hf/6-31g*", molecule=psi4.geometry(geom), return_wfn=True
        )
        esp = np.asarray(
            psi4.core.ESPPropCalc(wfn).compute_esp_over_grid_in_memory(
                psi4.core.Matrix.from_array(points)
            )
        )
        coul = psi4.constants.bohr2angstroms / np.linalg.norm(
            points[:, None] - xyz, axis=2
        )
        x = coul[:, site] - coul[:, si]
        y = esp - coul @ fixed
        records.append((smiles, seed, train, x, y))
        np.savez_compressed(
            out / f"ref-{len(records)}.npz",
            xyz=xyz,
            points=points,
            esp=esp,
            fixed=fixed,
            **{("site" if vinyl else "oxygen"): site},
            silicon=si,
            energy_hartree=energy,
        )
    delta = round(
        sum(np.mean(x * y) for _, _, train, x, y in records if train)
        / sum(np.mean(x * x) for _, _, train, x, y in records if train),
        6,
    )
    values = [
        dict(
            smiles=s,
            seed=k,
            training=t,
            zero_rmse=float(np.mean(y**2) ** 0.5),
            fit_rmse=float(np.mean((y - x * delta) ** 2) ** 0.5),
        )
        for s, k, t, x, y in records
    ]
    (out / "fit.json").write_text(
        json.dumps(
            dict(
                **{("carbon_increment_e" if vinyl else "oxygen_increment_e"): delta},
                method="HF/6-31G*",
                esp_units="Eh/e",
                curves=values,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--vinyl", action="store_true")
    args = p.parse_args()
    fit(args.out.resolve(), args.vinyl)
