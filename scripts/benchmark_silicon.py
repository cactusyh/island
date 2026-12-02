"""Replay a fixed final-graph Si panel with native assignment, forces and short MD."""

import argparse
import contextlib
import io
import json
import os
import re
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.builders import build_linear_polymer
from island.chemistry import to_rdkit
from island.epoxy.chemistry import monomer
from island.epoxy.gaff import sources
from island.epoxy.parameters import rows
from island.epoxy.validation import evaluate
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_diagnostics import assignment_failure
from island.forcefields.emc import _field_sources
from island.workflows.recipe_config import RecipeMD
from island.workflows.recipe_md import radonpy_input, run_segment

PANEL = Path(__file__).resolve().parents[1] / "docs/evidence/phase_4j138/panel.json"


def molecule(case):
    if "dp" not in case:
        mol = monomer(case["input"], 2026)
        # RDKit embeds disconnected fragments independently at the origin.
        # Separate their bounding boxes before evaluating ion-pair forces.
        separate_fragments(mol)
        return mol
    head, tail = case["end_groups"]
    system = build_linear_polymer(
        case["input"],
        dp=case["dp"],
        random_seed=2026,
        head_end_group=head,
        tail_end_group=tail,
        add_hydrogens=True,
    )
    return to_rdkit(system).mol


def separate_fragments(mol, gap=6.0):
    fragments = Chem.GetMolFrags(mol)
    if len(fragments) < 2:
        return
    xyz = mol.GetConformer().GetPositions()
    edge = float(xyz[list(fragments[0]), 0].max())
    for fragment in fragments[1:]:
        indices = list(fragment)
        xyz[indices, 0] += edge + gap - xyz[indices, 0].min()
        edge = float(xyz[indices, 0].max())
    for i, pos in enumerate(xyz):
        mol.GetConformer().SetAtomPosition(i, pos)


def probe(case, field, directory, work, lammps, hashes, *, graph=None):
    row = {
        "case": case["case"],
        "set": case["set"],
        "field": field,
        "field_sha256": hashes,
        "assignment": "failed",
        "force": "unmeasured",
        "md": "unmeasured",
    }
    log = io.StringIO()
    try:
        if graph is None:
            mol = molecule(case)
            graph = mol
        else:
            from island.forcefields._emc_graph_input import chemical_input

            mol = Chem.AddHs(chemical_input(graph)[0])
        row["smiles"] = Chem.MolToSmiles(mol)
        opts = (
            {"field_dir": directory, "backend_timeout": 30}
            if directory
            else {"charge": "gasteiger"}
        )
        with contextlib.redirect_stdout(log):
            a = assign_polymer_parameters(graph, field, **opts)
        if directory:
            data, params = a.data, a.parameters
        else:
            data, params = radonpy_input(a, [50.0, 50.0, 50.0])
        atoms = rows(data, "Atoms")
        charge = sum(float(r[3]) for r in atoms)
        if (
            len(atoms) != mol.GetNumAtoms()
            or abs(charge - Chem.GetFormalCharge(mol)) > 1e-5
        ):
            raise ValueError("Atom count or net charge mismatch")
        counts = {
            k: int(n)
            for n, k in re.findall(
                r"(?m)^[ \t]*(\d+)[ \t]+(atoms|bonds|angles|dihedrals|impropers)[ \t]*$",
                data,
            )
        }
        if counts.get("atoms") != len(atoms):
            raise ValueError("Native topology header disagrees with Atoms section")
        row.update(assignment="passed", net_charge=charge, counts=counts)
        row["force"] = "failed"
        _, _, force, energy = evaluate(work / "initial", data, params, lammps)
        if not np.isfinite(force).all() or not np.isfinite(energy).all():
            raise ValueError("Nonfinite native evaluation")
        row.update(
            force="passed",
            max_force=float(np.abs(force).max()),
            energies=energy.tolist(),
            md="failed",
        )
        dest = work / "nvt"
        dest.mkdir()
        row["segment"] = run_segment(
            work / "initial",
            dest,
            RecipeMD(timestep_fs=0.5, sample_every=10),
            50,
            "nvt",
            173,
            lammps,
        )
        row["md"] = "passed"
    except Exception as exc:  # noqa: BLE001 -- retain every attempted case
        row["diagnostic"] = assignment_failure(exc)
        if log.getvalue():
            row["backend_log"] = log.getvalue()[-1500:]
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("field", choices=["gaff", "gaff2", "pcff", "opls"])
    p.add_argument("--field-dir", type=Path)
    p.add_argument("--panel", type=Path, default=PANEL)
    args = p.parse_args()
    if bool(args.field_dir) != (args.field in ("pcff", "opls")):
        p.error("EMC fields require --field-dir")
    args.out.mkdir(parents=True, exist_ok=False)
    if args.field_dir:
        hashes = _field_sources(
            "pcff" if args.field == "pcff" else "opls/2024/opls-aa",
            None,
            args.field_dir,
        )[3]
    else:
        hashes = sources(args.field)[1]
    results = []
    cases = json.loads(args.panel.read_text())
    names = [c["case"] for c in cases]
    if (
        not names
        or len(names) != len(set(names))
        or any(not re.fullmatch(r"[A-Za-z0-9_-]+", n) for n in names)
    ):
        p.error("Panel case names must be unique path-safe identifiers")
    for case in cases:
        results.append(
            probe(
                case,
                args.field,
                args.field_dir,
                args.out / case["case"],
                os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                hashes,
            )
        )
    (args.out / "results.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
