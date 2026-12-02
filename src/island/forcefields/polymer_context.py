"""Map final-graph chemical motifs to construction provenance, without guessing coverage."""

from rdkit import Chem

from island.forcefields._emc_graph_input import chemical_input
from island.forcefields.assignment_core.schema import ChemicalGraph

MOTIFS = {
    "imide": "[#7]([#6](=[#8]))[#6](=[#8])",
    "carbamate_connection": "[#7][#6](=[#8])[#8]",
    "carbamic_acid": "[#7][#6](=[#8])[OX2H1]",
    "urea": "[#7][#6](=[#8])[#7]",
    "nitrile": "[#6]#[#7]",
    "aryl_bromide": "[c][Br]",
    "amide_connection": "[#7][#6](=[#8])",
    "aryl_trifluoromethyl_ether": "[c][OX2][CX4]([F])([F])[F]",
    "pyridine_ring": "[n;r6]1[c;r6][c;r6][c;r6][c;r6][c;r6]1",
    "thiophene_ring": "[s;r5]1[c;r5][c;r5][c;r5][c;r5]1",
    "sulfone": "[#16X4](=[#8])(=[#8])",
}


def _carbamate_environment(mol, match, sites, roles):
    """Separate acid, ester and ionic environments; these are not OPLS types."""
    nitrogen, carbonyl, oxygen, single_oxygen = (mol.GetAtomWithIdx(i) for i in match)
    other = [
        a
        for a in single_oxygen.GetNeighbors()
        if a.GetIdx() != carbonyl.GetIdx() and a.GetAtomicNum() != 1
    ]
    neutral = all(a.GetFormalCharge() == 0 for a in (nitrogen, carbonyl, oxygen))
    if (
        neutral
        and single_oxygen.GetFormalCharge() == 0
        and single_oxygen.GetTotalNumHs(includeNeighbors=True) == 1
        and not other
    ):
        state = "neutral_carbamic_acid"
    elif (
        neutral
        and single_oxygen.GetFormalCharge() == -1
        and not single_oxygen.GetTotalNumHs(includeNeighbors=True)
        and not other
    ):
        state = "carbamate_anion"
    elif (
        neutral
        and single_oxygen.GetFormalCharge() == 0
        and not single_oxygen.GetTotalNumHs(includeNeighbors=True)
        and len(other) == 1
        and other[0].GetAtomicNum() == 6
    ):
        state = (
            "carbamic_anhydride"
            if any(
                b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetOtherAtom(other[0]).GetAtomicNum() == 8
                for b in other[0].GetBonds()
            )
            else "carbamate_ester"
        )
    else:
        state = "other_carbamate_environment"
    return {
        "carbamate_state": state,
        "nitrogen_hydrogens": nitrogen.GetTotalNumHs(includeNeighbors=True),
        "nitrogen_formal_charge": nitrogen.GetFormalCharge(),
        "single_oxygen_site": sites[single_oxygen.GetIdx()],
        "single_oxygen_formal_charge": single_oxygen.GetFormalCharge(),
        "oxygen_terminal_attachments": sorted(
            roles[sites[single_oxygen.GetIdx()]]
            & {"head_attachment", "tail_attachment"}
        ),
        "parameter_support": "not_inferred_from_structure",
    }


def _imide_environment(mol, match):
    """Distinguish imide families without assigning a force-field type."""
    nitrogen, carbonyls = match[0], {match[1], match[3]}
    atom = mol.GetAtomWithIdx(nitrogen)
    substituents = [
        n
        for n in atom.GetNeighbors()
        if n.GetIdx() not in carbonyls and n.GetAtomicNum() != 1
    ]
    if atom.GetTotalNumHs(includeNeighbors=True):
        substitution = "NH"
    elif len(substituents) == 1 and substituents[0].GetAtomicNum() == 6:
        other = substituents[0]
        substitution = (
            "N_aryl"
            if other.GetIsAromatic()
            else "N_alkyl"
            if other.GetHybridization() == Chem.HybridizationType.SP3
            else "N_other"
        )
    else:
        substitution = "N_other"
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    common = [r for r in rings if {nitrogen, *carbonyls} <= r]
    return {
        "imide_substitution": substitution,
        "imide_ring_sizes": sorted({len(r) for r in common}),
        "imide_fused": any(
            len(r & other) >= 2 for r in common for other in rings if r != other
        ),
        "imide_ring_unsaturated": any(
            b.GetBeginAtomIdx() in r
            and b.GetEndAtomIdx() in r
            and (b.GetIsAromatic() or b.GetBondType() == Chem.BondType.DOUBLE)
            # Amide C-N aromaticity alone is not alpha-carbon unsaturation.
            and b.GetBeginAtomIdx() not in {nitrogen, *carbonyls}
            and b.GetEndAtomIdx() not in {nitrogen, *carbonyls}
            for r in common
            for b in mol.GetBonds()
        ),
    }


def polymer_context(graph):
    """Roles are construction facts; motifs are co-occurrences, not causal diagnoses.

    A ChemicalGraph retains its complete PolymerSpec. Rebuilding only the
    pre-edit graph restores the builder's atom provenance, which normalize
    intentionally omits from RDKit JSON. Added branch sites follow that prefix.
    For other graph inputs we report chemistry but leave architecture unknown.
    """
    mol, sites, _ = chemical_input(graph)
    roles = {s: set() for s in sites}
    repeats, junctions = {}, []
    provenance = "not_available"
    if isinstance(graph, ChemicalGraph):
        from island.builders.polymer import build_polymer_from_sequence

        spec = graph.spec
        base = build_polymer_from_sequence(
            dict(spec.repeat_units),
            spec.sequence or (spec.repeat_units[0][0],) * spec.degree_of_polymerization,
            generate_3d=False,
            add_hydrogens=False,
            tacticity=spec.tacticity,
            stereo_seed=spec.stereo_seed,
            head_end_group=spec.end_groups[0],
            tail_end_group=spec.end_groups[1],
        )
        provenance = "polymer_spec_and_builder_site_mapping"
        for site, atom in base.topology.sites.items():
            if mol.GetAtomWithIdx(site - 1).GetSymbol() != atom.element:
                raise ValueError(
                    "Polymer construction provenance no longer maps to graph"
                )
            meta = atom.metadata
            repeats[site] = {
                k: meta[k]
                for k in (
                    "repeat_unit_index",
                    "repeat_unit_type",
                    "source_repeat_atom_index",
                )
                if k in meta
            }
            roles[site].add("end_group" if "end_group_role" in meta else "repeat")
        for end in ("head", "tail"):
            roles[base.metadata["polymer"][end + "_site_id"]].add(end + "_attachment")
        for bond in mol.GetBonds():
            a, b = (sites[i] for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            if a not in repeats or b not in repeats:
                continue
            ra, rb = repeats[a], repeats[b]
            if "end_group" in roles[a] or "end_group" in roles[b]:
                continue
            if ra.get("repeat_unit_index") != rb.get("repeat_unit_index"):
                cross = any({a, b} == {c.site1, c.site2} for c in spec.crosslinks)
                if cross:
                    continue
                kind = (
                    "sequence_junction"
                    if ra.get("repeat_unit_type") != rb.get("repeat_unit_type")
                    else "repeat_junction"
                )
                junctions.append({"sites": [a, b], "kind": kind})
                roles[a].add(kind)
                roles[b].add(kind)
        for branch in spec.branches:
            roles[branch.anchor_site].add("branch_anchor")
        for cross in spec.crosslinks:
            junctions.append({"sites": [cross.site1, cross.site2], "kind": "crosslink"})
            for s in (cross.site1, cross.site2):
                roles[s].add("crosslink_anchor")
        for atom, site in zip(mol.GetAtoms(), sites, strict=True):
            if site not in repeats and atom.GetAtomicNum() != 1:
                roles[site].add("branch")
        for atom, site in zip(mol.GetAtoms(), sites, strict=True):
            if atom.GetAtomicNum() == 1 and not roles[site]:
                roles[site].add("hydrogen")
                for parent in atom.GetNeighbors():
                    roles[site].update(roles[sites[parent.GetIdx()]])
    motifs = []
    for name, smarts in MOTIFS.items():
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            mapped = [sites[i] for i in match]
            row = {
                "motif": name,
                "sites": mapped,
                "roles": sorted(set().union(*(roles[s] for s in mapped))),
            }
            if name == "imide":
                n = mol.GetAtomWithIdx(match[0])
                row["nitrogen_substitution"] = (
                    "NH" if n.GetTotalNumHs(includeNeighbors=True) else "N_substituted"
                )
                row.update(_imide_environment(mol, match))
            if name == "carbamate_connection":
                row.update(_carbamate_environment(mol, match, sites, roles))
            motifs.append(row)
    terminations = []
    if isinstance(graph, ChemicalGraph):
        for end, cap in zip(("head", "tail"), graph.spec.end_groups, strict=True):
            attachment = next(s for s in sites if end + "_attachment" in roles[s])
            terminations.append(
                {
                    "end": end,
                    "attachment_site": attachment,
                    "declared_end_group": cap,
                    "cap_kind": "hydrogen" if cap is None else "explicit_fragment",
                    "carbamate_oxygen_states": [
                        m["carbamate_state"]
                        for m in motifs
                        if m["motif"] == "carbamate_connection"
                        and m["single_oxygen_site"] == attachment
                    ],
                }
            )
    return {
        "provenance": provenance,
        "sites": [
            {"site_id": s, "roles": sorted(roles[s]), **repeats.get(s, {})}
            for s in sites
        ],
        "junctions": junctions,
        "motifs": motifs,
        "terminations": terminations,
        "interpretation": "Structural context only; not missing-parameter localization or completeness",
    }
