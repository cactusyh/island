"""Exact RDKit sanitization with bridge-decomposed ring perception.

Every cycle lies within one component after graph bridges are removed. RDKit's
full SymmSSSR runs on those components; the complete chemical graph is restored
before any valence, aromaticity or stereochemistry operation. Atom order stays
fixed; cyclic bonds precede bridges in the returned molecule.
"""

from rdkit import Chem

from island.chemistry._graph_traversal import indexed_bonds
from island.chemistry._stereo_transfer import transfer_stereo

MIN_ATOMS = 2000
COVALENT = {
    Chem.BondType.SINGLE,
    Chem.BondType.DOUBLE,
    Chem.BondType.TRIPLE,
    Chem.BondType.AROMATIC,
}


def bridge_indices(mol):
    """Iterative Tarjan traversal: exact bridge bonds in O(atoms + bonds)."""
    neighbors = [[] for _ in range(mol.GetNumAtoms())]
    for b in indexed_bonds(mol):
        a, c, i = b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetIdx()
        neighbors[a].append((c, i))
        neighbors[c].append((a, i))
    discovery, low, parent, edge = {}, {}, {}, {}
    bridges = set()
    for root in range(mol.GetNumAtoms()):
        if root in discovery:
            continue
        discovery[root] = low[root] = len(discovery)
        stack = [(root, iter(neighbors[root]))]
        while stack:
            node, children = stack[-1]
            try:
                other, bond = next(children)
            except StopIteration:
                stack.pop()
                if node in parent:
                    previous = parent[node]
                    if low[node] > discovery[previous]:
                        bridges.add(edge[node])
                    low[previous] = min(low[previous], low[node])
                continue
            if bond == edge.get(node):
                continue
            if other in discovery:
                low[node] = min(low[node], discovery[other])
            else:
                parent[other], edge[other] = node, bond
                discovery[other] = low[other] = len(discovery)
                stack.append((other, iter(neighbors[other])))
    return bridges


def _copy_properties(source, dest):
    for name, value in source.GetPropsAsDict(
        includePrivate=True, includeComputed=False
    ).items():
        setter = {
            bool: dest.SetBoolProp,
            int: dest.SetIntProp,
            float: dest.SetDoubleProp,
            str: dest.SetProp,
        }.get(type(value))
        if setter is None:
            raise ValueError("Unsupported property in ring decomposition")
        setter(name, value)


def ring_graph(mol):
    """Return an owned atom-order-preserving graph with exact component SymmSSSR."""
    bridges = bridge_indices(mol)
    work = Chem.RWMol()
    _copy_properties(mol, work)
    for atom in mol.GetAtoms():
        work.AddAtom(Chem.Atom(atom))

    def add(b):
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        work.AddBond(a, c, b.GetBondType())
        dest = work.GetBondBetweenAtoms(a, c)
        dest.SetIsAromatic(b.GetIsAromatic())
        dest.SetIsConjugated(b.GetIsConjugated())
        dest.SetBondDir(b.GetBondDir())
        dest.SetStereo(b.GetStereo())
        _copy_properties(b, dest)

    for b in indexed_bonds(mol):
        if b.GetIdx() not in bridges:
            add(b)
    Chem.GetSymmSSSR(work)
    # Adding bridges cannot change cycles; RDKit retains the computed ring cache.
    for b in indexed_bonds(mol):
        if b.GetIdx() in bridges:
            add(b)
    work.UpdatePropertyCache(strict=True)
    # Inserting bridges changes neighbor order. Preserve tetrahedral parity and
    # E/Z controls using atom identities, not a blind copy of local chiral tags.
    transfer_stereo(work, mol, {i: i for i in range(mol.GetNumAtoms())})
    for conf in mol.GetConformers():
        work.AddConformer(Chem.Conformer(conf), assignId=False)
    return work.GetMol()


def _can_decompose(mol):
    # Preserve representations that ring_graph does not reconstruct. Older
    # supported RDKit builds may not expose every sanitization operation.
    if not hasattr(Chem, "CleanupAtropisomers") or not hasattr(
        Chem.SanitizeFlags, "SANITIZE_CLEANUP_ORGANOMETALLICS"
    ):
        return False
    if mol.GetStereoGroups() or Chem.GetMolSubstanceGroups(mol):
        return False
    if any(
        a.HasQuery()
        or a.GetChiralTag()
        not in (
            Chem.ChiralType.CHI_UNSPECIFIED,
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        )
        for a in mol.GetAtoms()
    ):
        return False
    return all(
        not b.HasQuery()
        and b.GetBondType() in COVALENT
        and b.GetStereo()
        in (
            Chem.BondStereo.STEREONONE,
            Chem.BondStereo.STEREOANY,
            Chem.BondStereo.STEREOE,
            Chem.BondStereo.STEREOZ,
            Chem.BondStereo.STEREOCIS,
            Chem.BondStereo.STEREOTRANS,
        )
        for b in indexed_bonds(mol)
    )


def sanitize(mol):
    """Return sanitized graph; perform every standard RDKit sanitization stage."""
    if mol.GetNumAtoms() < MIN_ATOMS or not _can_decompose(mol):
        Chem.SanitizeMol(mol)
        return mol
    flags = Chem.SanitizeFlags
    Chem.SanitizeMol(
        mol,
        sanitizeOps=flags.SANITIZE_CLEANUP
        | flags.SANITIZE_CLEANUP_ORGANOMETALLICS
        | flags.SANITIZE_PROPERTIES,
    )
    # Cleanup can introduce dative bonds; retain ordinary handling in that case.
    if any(b.GetBondType() not in COVALENT for b in indexed_bonds(mol)):
        Chem.SanitizeMol(mol)
        return mol
    work = ring_graph(mol)
    Chem.Kekulize(work, clearAromaticFlags=True)
    Chem.AssignRadicals(work)
    Chem.SetAromaticity(work)
    Chem.SetConjugation(work)
    Chem.SetHybridization(work)
    Chem.CleanupChirality(work)
    Chem.CleanupAtropisomers(work)
    # MolOps::adjustHs is not separately exposed. Preserve its disappearing-H
    # correction using the pre-update implicit count (e.g. pyrrole [nH]). Calling
    # SanitizeMol(ADJUSTHS) here would first refresh that count and lose the H.
    for atom in work.GetAtoms():
        before = atom.GetNumImplicitHs()
        explicit = atom.GetNumExplicitHs()
        atom.UpdatePropertyCache(strict=False)
        lost = before - atom.GetNumImplicitHs()
        if lost > 0:
            atom.SetNumExplicitHs(explicit + lost)
            atom.UpdatePropertyCache(strict=False)
    work.UpdatePropertyCache(strict=True)
    return work
