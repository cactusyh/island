"""Cross-check native carbamate propers against BOSS and GROMACS RB functions."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc import _field_sources
from island.forcefields.opls_polymer_v4 import SOURCE_SHA256

GMX_SHA256 = "145e6924f52fae7e93108fa3d674f31a53aea10c80b13dd89abf0b011adfd4fa"


def check(field, gromacs):
    root, _, _, _ = _field_sources("opls/2024/opls-aa", None, field)
    boss = root / "field/opls/2024/src/oplsaa.par"
    if (
        sha256(boss.read_bytes()).hexdigest() != SOURCE_SHA256
        or sha256(gromacs.read_bytes()).hexdigest() != GMX_SHA256
    ):
        raise ValueError("Parameter source differs from pinned BOSS/GROMACS identity")
    assigned = assign_polymer_parameters(
        Chem.MolFromSmiles("COC(=O)N(C)C"), "opls", field_dir=field
    )
    if "dihedral_style\tmulti/harmonic" not in assigned.parameters:
        raise ValueError("Unexpected native proper function")
    phi = np.linspace(-np.pi, np.pi, 721)
    results = []
    for source_id, target, raw_types in (
        ("302", "c4,n3tc,c3oe,o2s", ["CT", "N", "C", "OS"]),
        ("304", "c4oe,o2s,c3oe,n3tc", ["CT", "OS", "C", "N"]),
    ):
        exported = [
            r
            for r in assigned.parameters.splitlines()
            if r.startswith("dihedral_coeff") and r.split("#")[-1].strip() == target
        ]
        gmx_rows = [
            r
            for r in gromacs.read_text().splitlines()
            if r.split()[:4] == raw_types
            and len(r.split()) > 10
            and r.split()[4] == "3"
        ]
        boss_rows = [
            r
            for r in boss.read_text().splitlines()
            if r.split()[:1] == [source_id] and "carbamates" in r
        ]
        if len(exported) != 1 or len(gmx_rows) != 1 or not boss_rows:
            raise ValueError("Ambiguous or missing source/export row")
        coefficients = list(map(float, exported[0].split("#")[0].split()[2:]))
        rb = list(map(float, gmx_rows[0].split()[5:11]))
        v = list(map(float, boss_rows[0].split()[1:5]))
        native = sum(k * np.cos(phi) ** i for i, k in enumerate(coefficients))
        opls = sum(
            k / 2 * (1 + (-1) ** i * np.cos((i + 1) * phi)) for i, k in enumerate(v)
        )
        # GROMACS RB uses psi=phi-pi and kJ/mol; native multi/harmonic uses
        # cos(phi) and kcal/mol. Odd powers therefore have opposite signs.
        gmx = sum(k * np.cos(phi - np.pi) ** i for i, k in enumerate(rb)) / 4.184
        errors = {
            "boss_max_abs_kcal_mol": float(np.max(np.abs(native - opls))),
            "gromacs_max_abs_kcal_mol": float(np.max(np.abs(native - gmx))),
        }
        if max(errors.values()) > 1e-5:
            raise ValueError(f"Source function mismatch: {errors}")
        results.append(
            {
                "target": target,
                "boss_source_rows": boss_rows,
                "gromacs_source_row": gmx_rows[0],
                "native_export": exported[0],
                "samples": len(phi),
                **errors,
            }
        )
    return {
        "boss_sha256": SOURCE_SHA256,
        "gromacs_ffbonded_sha256": GMX_SHA256,
        "field_sha256": assigned.field_sha256,
        "results": results,
        "scope": "Analytic parameter-function parity only, not new QM or physical validation",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("field", type=Path)
    p.add_argument("gromacs_ffbonded", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    a.output.write_text(json.dumps(check(a.field, a.gromacs_ffbonded), indent=2) + "\n")


if __name__ == "__main__":
    main()
