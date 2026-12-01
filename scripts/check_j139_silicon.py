"""Check actual exported increments and native energy gradients on terminal types."""

import argparse
import json
import os
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.epoxy.parameters import rows
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.pcff_silyl_ether import O_INCREMENT
from island.forcefields.pcff_vinyl_siloxane import CARBON_INCREMENT
from scripts.benchmark_silicon import PANEL, molecule
from scripts.validate_j107 import numerical_check


def check(field, zero, out, *, vinyl=False):
    out.mkdir(parents=True, exist_ok=False)
    records = []
    if vinyl:
        cases = {"vinyl-disiloxane", "vinyl-PDMS", "vinyltrimethylsilane", "PDMS-TMS"}
        query = Chem.MolFromSmarts("[CH2]=[CH]-[Si](-[CH3])(-[CH3])-[O]")
        increment = CARBON_INCREMENT
    else:
        cases = {
            "methoxytrimethylsilane",
            "PDMS-methyl",
            "PDMS-H",
            "D4",
            "PDMS-TMS",
            "silyl-PEG",
        }
        query = Chem.MolFromSmarts("[C]-O-[Si]")
        increment = O_INCREMENT
    for case in json.loads(PANEL.read_text()):
        if case["case"] not in cases:
            continue
        m = molecule(case)
        q = []
        for d in (zero, field):
            a = assign_emc_graph(m, "pcff", field_dir=d)
            charges = {int(r[0]): float(r[3]) for r in rows(a.data, "Atoms")}
            q.append(
                np.array([charges[a.site_to_atom_id[i]] for i in range(len(charges))])
            )
        delta = np.zeros(len(q[0]))
        for _, site, si, *_ in m.GetSubstructMatches(query):
            delta[site] += increment
            delta[si] -= increment
        err = float(np.max(np.abs(q[1] - q[0] - delta)))
        # EMC serializes site charges to four decimals.
        if err > 5.01e-5:
            raise ValueError(f"Wrong increment sign or site: {err}")
        record = numerical_check(
            m,
            "pcff",
            field,
            out / case["case"],
            os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            gradient_site=next(
                a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 14
            ),
            ewald_accuracy=1e-10,
            coulomb_table=False,
        )
        records.append(dict(case=case["case"], max_charge_error_e=err, **record))
    (out / "result.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("field", "zero", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("--vinyl", action="store_true")
    a = p.parse_args()
    check(a.field, a.zero, a.out, vinyl=a.vinyl)
