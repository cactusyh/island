"""Finite precursor/product witnesses for custom siloxane stencil libraries."""

from rdkit import Chem

from .chemistry import SILANE, react
from .precursors import graphs


def witnesses(components, *, limit=64):
    """Enumerate distinct inputs and single additions before packing any atoms.

    This is a finite validation domain. Overlapping later reaction environments
    must still pass assign_network on the actual graph at every cure stage.
    """
    unique = {}
    for mol in graphs(components, SILANE):
        key = Chem.MolToSmiles(mol, isomericSmiles=True)
        unique.setdefault(key, mol)
    parts = list(unique.values())
    if any(SILANE.substrates(m) and SILANE.donors(m) for m in parts):
        raise ValueError(
            "Custom siloxane libraries require separate vinyl and hydride precursors"
        )
    if len(parts) > limit:
        raise ValueError("Too many distinct siloxane precursor witnesses")
    for substrate in parts:
        for donor in parts:
            for c, v in SILANE.substrates(substrate).items():
                for si, hs in SILANE.donors(donor).items():
                    offset = substrate.GetNumAtoms()
                    before = Chem.CombineMols(substrate, donor)
                    event = SILANE.event_type(c, v, si + offset, hs[0] + offset)
                    after = react(before, [event], SILANE)
                    key = Chem.MolToSmiles(after, isomericSmiles=True)
                    unique.setdefault(key, after)
                    if len(unique) > limit:
                        raise ValueError(
                            "Too many distinct siloxane product witnesses; split the campaign"
                        )
    return [(f"custom-{i:03d}", mol) for i, mol in enumerate(unique.values())]
