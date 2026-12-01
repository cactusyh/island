"""Replay Si-H/vinyl additions and check periodic topology by connected component."""

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.epoxy.chemistry import SILANE, react
from island.epoxy.cure import bound_cure_inputs, mixture
from island.epoxy.network import statistics
from island.epoxy.parameters import assign_network


def check(root):
    cfg, lib = bound_cure_inputs(
        root / "cure", root / "reaction-library/compiled/library.json"
    )
    if cfg.template != SILANE:
        raise ValueError("Expected silicone hydrosilylation")
    _, mol = mixture(cfg)
    formula = [a.GetAtomicNum() for a in mol.GetAtoms()]
    initial_vinyl = len(SILANE.substrates(mol))
    initial_hydrides = len(SILANE.donors(mol))
    count = 0
    records = sorted(root.glob("cure/stage-*/record.json"))
    for record in records:
        stage = json.loads(record.read_text())
        events = [SILANE.event(e) for e in stage["events"]]
        mol = react(mol, events, SILANE)
        count += len(events)
        if (
            initial_vinyl - len(SILANE.substrates(mol)) != count
            or initial_hydrides - len(SILANE.donors(mol)) != count
        ):
            raise ValueError("Vinyl or Si-H balance changed during replay")
    bridge = Chem.MolFromSmarts("[Si]-[CH2]-[CH2]-[Si]")
    if len(mol.GetSubstructMatches(bridge)) != count or formula != [
        a.GetAtomicNum() for a in mol.GetAtoms()
    ]:
        raise ValueError(
            "Product bridges or atom identities disagree with event history"
        )
    endpoint = json.loads((root / "result.json").read_text())
    if endpoint["status"] != "completed" or endpoint["cure"] != stage["statistics"]:
        raise ValueError("Incomplete or mismatched public recipe result")
    atoms, terms = assign_network(mol, lib)
    if abs(sum(q for _, q in atoms) - Chem.GetFormalCharge(mol)) > 1e-5:
        raise ValueError("Final network charge mismatch")
    groups = []
    mapping = []
    fragments = Chem.GetMolFrags(mol, asMols=True, fragsMolAtomMapping=mapping)
    with np.load(record.parent / "state.npz") as state:
        for fragment, indices in zip(fragments, mapping, strict=True):
            obs = statistics(
                fragment,
                state["xyz"][list(indices)],
                state["box"],
                cfg.dgeba,
                cfg.hardener_count,
                SILANE,
            )
            groups.append({"atoms": len(indices), "winding_rank": obs["winding_rank"]})
    return dict(
        atoms=len(formula),
        bridges=count,
        connected_components=groups,
        total_charge_e=sum(q for _, q in atoms),
        term_counts={k: len(v) for k, v in terms.items()},
        stages=len(records),
        statistics=endpoint["cure"],
        target_reached=endpoint["target_reached"],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    print(json.dumps(check(p.parse_args().run), indent=2, allow_nan=False))
