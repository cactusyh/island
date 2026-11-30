"""Compare original LigParGen LAMMPS data with island's imported potential."""

import argparse
import json
import os
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.epoxy.dynamics import invoke, last_frame
from island.epoxy.validation import evaluate
from island.forcefields.ligpargen_backend import (
    STYLES,
    backend_status,
    import_ligpargen,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    fixture = Path("tests/fixtures/ligpargen_j118")
    original = (fixture / "benzene.lammps.lmp").read_text()
    mol = Chem.MolFromMolFile(str(fixture / "benzene.mol"), removeHs=False)
    lammps = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    results = []
    for name, dz in (("source", 0.0), ("out-of-plane", 0.15)):
        lines = original.splitlines()
        in_atoms = False
        for i, line in enumerate(lines):
            if line == "Atoms":
                in_atoms = True
                continue
            if in_atoms and line == "Bonds":
                break
            if in_atoms and line.strip():
                row = line.split()
                if row[0] == "1":
                    row[6] = str(float(row[6]) + dz)
                    lines[i] = " ".join(row)
        raw = "\n".join(lines) + "\n"
        assignment = import_ligpargen(
            raw,
            mol,
            source_sha256=sha256(raw.encode()).hexdigest(),
            charge_method="CM1A-LBCC",
        )
        directory = args.out / name / "original"
        directory.mkdir(parents=True)
        (directory / "native.data").write_text(raw)
        (directory / "check.in").write_text(
            "units real\natom_style full\nboundary p p p\n"
            + STYLES
            + "read_data native.data\nkspace_style ewald 1e-10\npair_modify table 0\nthermo_modify norm no\nrun 0\n"
            + 'print "$(ebond:%.15g) $(eangle:%.15g) $(edihed:%.15g) $(eimp:%.15g) $(evdwl:%.15g) $(ecoul:%.15g) $(elong:%.15g)" file energies.txt\n'
            + "write_dump all custom final.dump id x y z vx vy vz fx fy fz modify sort id format float %.16g\n"
        )
        invoke(lammps, ["-in", "check.in"], directory, "screen.log")
        _, _, _, _, reference_forces = last_frame(directory / "final.dump")
        reference = np.loadtxt(directory / "energies.txt")
        _, _, forces, energies = evaluate(
            args.out / name / "imported",
            assignment.data,
            assignment.parameters,
            lammps,
            direct_ewald=True,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        )
        de = float(np.max(np.abs(reference - energies)))
        df = float(np.max(np.abs(reference_forces - forces)))
        if de > 1e-8 or df > 1e-8:
            raise ValueError("Native export conversion changed energies or forces")
        results.append(
            {
                "case": name,
                "maximum_component_energy_error": de,
                "maximum_force_error": df,
                "energy_components_kcal_mol": energies.tolist(),
                "passed": True,
            }
        )
    result = {
        "checks": results,
        "upstream_source": json.loads((fixture / "source.json").read_text()),
        "live_backend": backend_status(
            os.environ.get("BOSSdir", "/nonexistent-boss"),
            os.environ.get("ISLAND_LIGPARGEN_ROOT", "/tmp/island-ligpargen-source"),
        ),
        "interpretation": "Original public provider outputs checked; not a live BOSS run or physical validation",
    }
    (args.out / "checks.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
