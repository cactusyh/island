"""Linear traversal retaining RDKit bond indices, without repeated indexed lookup."""


def indexed_bonds(mol):
    # GetBondWithIdx can traverse an edge list in some RDKit builds. Incident
    # bonds are directly available at each atom; fill slots to retain order.
    result = [None] * mol.GetNumBonds()
    for atom in mol.GetAtoms():
        for bond in atom.GetBonds():
            if bond.GetBeginAtomIdx() == atom.GetIdx():
                result[bond.GetIdx()] = bond
    return result
