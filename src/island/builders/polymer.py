"""Sequence-driven construction of finite, linear polymers from PSMILES."""

import math
import random
from collections.abc import Mapping, Sequence
from numbers import Real
from typing import Any

from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor

from island.builders._tacticity import prepare_stereochemical_sequence
from island.builders.sequence import PolymerSequence
from island.chemistry._stereo_assignment import assign_cip_sequence, verify_cip_sequence
from island.chemistry._stereo_transfer import transfer_stereo
from island.chemistry.psmiles import RepeatUnit, parse_psmiles
from island.chemistry.rdkit_adapter import from_rdkit
from island.chemistry.stereochemistry import (
    StereochemicalSequence,
    require_controllable_stereocenter,
)
from island.core import MolecularSystem
from island.exceptions import (
    EmbeddingError,
    InvalidRepeatUnitError,
    PolymerBuildError,
)

_CHAIN_ID_PROPERTY = "_island_chain_id"
_REPEAT_INDEX_PROPERTY = "_island_repeat_unit_index"
_REPEAT_TYPE_PROPERTY = "_island_repeat_unit_type"
_SOURCE_INDEX_PROPERTY = "_island_source_repeat_atom_index"
_GENERATED_HYDROGEN_PROPERTY = "_island_generated_hydrogen"
_STEREO_STATE_PROPERTY = "_island_repeat_unit_stereochemical_state"
_CONTROLLED_CENTER_PROPERTY = "_island_controllable_stereocenter"


def build_polymer_from_sequence(
    repeat_units: Mapping[str, str | RepeatUnit],
    sequence: Sequence[str] | PolymerSequence,
    *,
    polymer_type: str = "sequence_defined",
    generate_3d: bool = True,
    random_seed: int = 2026,
    add_hydrogens: bool = True,
    chain_id: str = "A",
    tacticity: str | None = None,
    stereo_seed: int = 2026,
    atactic_fraction: float = 0.5,
    coordinate_method: str = "etkdg",
    template_seed: int | None = None,
    assembly_seed: int | None = None,
    head_end_group: str | None = None,
    tail_end_group: str | None = None,
    stereo_assignments: Sequence[tuple[int, int, str]] = (),
    stereoregularity=None,
) -> MolecularSystem:
    """Build a finite linear polymer from an explicit repeat-unit sequence."""
    _validate_build_options(random_seed, chain_id, polymer_type)
    _validate_coordinate_options(
        generate_3d, coordinate_method, add_hydrogens, template_seed, assembly_seed
    )
    if isinstance(sequence, str):
        raise PolymerBuildError(
            "sequence must be a sequence of repeat-unit labels, not a bare string"
        )
    polymer_sequence = (
        sequence
        if isinstance(sequence, PolymerSequence)
        else PolymerSequence(tuple(sequence))
    )
    library = _parse_repeat_unit_library(repeat_units)
    if tacticity is not None and stereo_assignments:
        raise PolymerBuildError("Choose tacticity or explicit stereo_assignments")
    missing = set(polymer_sequence.repeat_unit_types) - set(library)
    if missing:
        raise PolymerBuildError(
            f"Sequence references undefined repeat-unit types: {sorted(missing)}"
        )
    generated_stereo = None
    if stereoregularity is not None:
        from island.chemistry.stereoregularity import assignments

        if tacticity is not None or stereo_assignments:
            raise PolymerBuildError(
                "Choose stereoregularity, tacticity or explicit stereo_assignments"
            )
        generated_stereo = assignments(
            library, polymer_sequence.identities, stereoregularity
        )
        stereo_assignments = generated_stereo
    stereochemical_sequence = prepare_stereochemical_sequence(
        library,
        polymer_sequence,
        tacticity=tacticity,
        stereo_seed=stereo_seed,
        atactic_fraction=atactic_fraction,
    )
    ordered_units = [library[identity] for identity in polymer_sequence.identities]
    polymer, unit_atom_maps, stereo_atom_indices = _assemble_heavy_atom_graph(
        ordered_units,
        polymer_sequence.identities,
        chain_id,
        stereochemical_sequence=stereochemical_sequence,
    )
    if head_end_group is not None or tail_end_group is not None:
        if coordinate_method == "local_templates":
            raise PolymerBuildError(
                "Explicit end groups currently require etkdg or 2D coordinates"
            )
        polymer = _attach_end_groups(
            polymer,
            unit_atom_maps[0][ordered_units[0].head.neighbor_atom_index],
            unit_atom_maps[-1][ordered_units[-1].tail.neighbor_atom_index],
            head_end_group,
            tail_end_group,
            chain_id,
        )
    # Replace each terminal placeholder with one H even for bracket atoms,
    # whose NoImplicit flag prevents RDKit from filling the missing valence.
    # Aromatic substituted N also needs an explicit H count to become [nH].
    for unit, mapping, point, cap in (
        (ordered_units[0], unit_atom_maps[0], ordered_units[0].head, head_end_group),
        (ordered_units[-1], unit_atom_maps[-1], ordered_units[-1].tail, tail_end_group),
    ):
        atom = polymer.GetAtomWithIdx(mapping[point.neighbor_atom_index])
        if cap is None and (
            atom.GetNoImplicit() or (atom.GetIsAromatic() and atom.GetAtomicNum() == 7)
        ):
            atom.SetNumExplicitHs(atom.GetNumExplicitHs() + 1)
    try:
        from island.chemistry._sanitize import sanitize

        polymer = sanitize(polymer)
    except Exception as error:
        raise PolymerBuildError(
            "The assembled head-to-tail polymer graph is chemically invalid"
        ) from error
    _transfer_repeat_stereo(polymer, ordered_units, unit_atom_maps)
    Chem.SetDoubleBondNeighborDirections(polymer)
    Chem.AssignStereochemistry(polymer, cleanIt=True, force=True)
    active_indices, active_states, inactive_indices = [], [], []
    if stereochemical_sequence is not None:
        potential = {
            s.centeredOn
            for s in Chem.FindPotentialStereo(polymer)
            if s.type == Chem.StereoType.Atom_Tetrahedral
        }
        for n, (index, state) in enumerate(
            zip(stereo_atom_indices, stereochemical_sequence.states, strict=True)
        ):
            if index not in potential and n in (0, len(ordered_units) - 1):
                inactive_indices.append(index)
                polymer.GetAtomWithIdx(index).SetChiralTag(
                    Chem.ChiralType.CHI_UNSPECIFIED
                )
            else:
                active_indices.append(index)
                active_states.append(state)
        assign_cip_sequence(polymer, active_indices, active_states)

    explicit_indices, explicit_states = [], []
    for repeat_index, source_index, state in stereo_assignments:
        if (
            type(repeat_index) is not int
            or type(source_index) is not int
            or not 0 <= repeat_index < len(unit_atom_maps)
            or source_index not in unit_atom_maps[repeat_index]
            or state not in ("R", "S")
        ):
            raise PolymerBuildError("Invalid explicit stereo assignment")
        explicit_indices.append(unit_atom_maps[repeat_index][source_index])
        explicit_states.append(state)
    if len(set(explicit_indices)) != len(explicit_indices):
        raise PolymerBuildError("Duplicate explicit stereo site")
    if explicit_indices:
        assign_cip_sequence(polymer, explicit_indices, explicit_states)

    head_atom_index = unit_atom_maps[0][ordered_units[0].head.neighbor_atom_index]
    tail_atom_index = unit_atom_maps[-1][ordered_units[-1].tail.neighbor_atom_index]
    if add_hydrogens:
        polymer = Chem.AddHs(polymer)
        _annotate_generated_hydrogens(polymer)
    Chem.AssignStereochemistry(polymer, cleanIt=True, force=True)
    if stereochemical_sequence is not None:
        verify_cip_sequence(polymer, active_indices, active_states)
    if explicit_indices:
        verify_cip_sequence(polymer, explicit_indices, explicit_states)

    coordinate_kind = _generate_coordinates(
        polymer,
        generate_3d=generate_3d,
        random_seed=random_seed,
        coordinate_method=coordinate_method,
    )
    if generate_3d and coordinate_method != "local_templates":
        from island.chemistry._stereo_transfer import verify_bond_geometry

        verify_bond_geometry(polymer)
    conversion = from_rdkit(polymer)
    system = conversion.system
    _transfer_atom_provenance(system, polymer, conversion.rdkit_index_to_site_id)
    if coordinate_method == "graph_only":
        from island.core import Coordinates

        system.coordinates = Coordinates()
        system.metadata["coordinate_source"] = "graph_only"
    system.metadata["polymer"] = {
        "architecture": "linear",
        "polymer_type": polymer_type,
        "sequence": list(polymer_sequence.identities),
        "repeat_unit_definitions": {
            identity: repeat.original_psmiles for identity, repeat in library.items()
        },
        "degree_of_polymerization": polymer_sequence.number_of_repeat_units,
        "number_of_repeat_units": polymer_sequence.number_of_repeat_units,
        "composition_counts": polymer_sequence.composition_counts,
        "number_of_inter_repeat_unit_bonds": (
            polymer_sequence.number_of_repeat_units - 1
        ),
        "chain_id": chain_id,
        "head_site_id": conversion.rdkit_index_to_site_id[head_atom_index],
        "tail_site_id": conversion.rdkit_index_to_site_id[tail_atom_index],
        "coordinates": coordinate_kind,
    }
    if head_end_group is not None or tail_end_group is not None:
        system.metadata["polymer"]["end_groups"] = {
            "head": head_end_group,
            "tail": tail_end_group,
            "policy": "explicit_single_dummy_single_bond_v1",
        }
    if polymer_sequence.generation_metadata:
        system.metadata["polymer"]["sequence_generation"] = dict(
            polymer_sequence.generation_metadata
        )
    if explicit_indices:
        system.metadata["polymer"]["explicit_stereo_assignments"] = {
            "index_convention": "zero-based repeat and original PSMILES atom indices",
            "states": list(stereo_assignments),
            "final_site_ids": [
                conversion.rdkit_index_to_site_id[i] for i in explicit_indices
            ],
            "convention": "final_graph_absolute_cip",
        }
        if generated_stereo is not None:
            from dataclasses import asdict

            system.metadata["polymer"]["stereoregularity"] = asdict(stereoregularity)
    if stereochemical_sequence is not None:
        system.metadata["polymer"].update(
            {
                "tacticity": stereochemical_sequence.tacticity,
                "stereo_seed": stereochemical_sequence.stereo_seed,
                "atactic_fraction": stereochemical_sequence.inverted_fraction,
                "requested_stereochemical_sequence": list(
                    stereochemical_sequence.states
                ),
                "stereochemical_sequence": [
                    None if i in inactive_indices else state
                    for i, state in zip(
                        stereo_atom_indices, stereochemical_sequence.states, strict=True
                    )
                ],
                "terminal_achiral_site_ids": [
                    conversion.rdkit_index_to_site_id[i] for i in inactive_indices
                ],
                "stereochemical_reference_state": (
                    stereochemical_sequence.reference_state
                ),
                "stereochemistry_convention": "final_graph_absolute_cip",
            }
        )
    if coordinate_method == "local_templates":
        from island.conformations.local_templates import (
            LocalTemplateConformationGenerator,
        )

        result = LocalTemplateConformationGenerator(
            template_seed=random_seed if template_seed is None else template_seed,
            assembly_seed=random_seed if assembly_seed is None else assembly_seed,
        ).generate(system)
        system = result.apply_to(system, copy=False)
    return system


def build_linear_polymer(
    psmiles: str,
    *,
    dp: int,
    generate_3d: bool = True,
    random_seed: int = 2026,
    add_hydrogens: bool = True,
    chain_id: str = "A",
    tacticity: str | None = None,
    stereo_seed: int = 2026,
    atactic_fraction: float = 0.5,
    coordinate_method: str = "etkdg",
    template_seed: int | None = None,
    assembly_seed: int | None = None,
    head_end_group: str | None = None,
    tail_end_group: str | None = None,
    stereoregularity=None,
) -> MolecularSystem:
    """Build a finite linear homopolymer with ``dp`` total repeat units."""
    _validate_dp(dp)
    system = build_polymer_from_sequence(
        {"A": psmiles},
        PolymerSequence(
            ("A",) * dp,
            {"strategy": "homopolymer", "degree_of_polymerization": dp},
        ),
        polymer_type="homopolymer",
        generate_3d=generate_3d,
        random_seed=random_seed,
        add_hydrogens=add_hydrogens,
        chain_id=chain_id,
        tacticity=tacticity,
        stereo_seed=stereo_seed,
        atactic_fraction=atactic_fraction,
        coordinate_method=coordinate_method,
        template_seed=template_seed,
        assembly_seed=assembly_seed,
        head_end_group=head_end_group,
        tail_end_group=tail_end_group,
        stereoregularity=stereoregularity,
    )
    system.metadata["polymer"]["source_psmiles"] = psmiles
    return system


def build_alternating_copolymer(
    psmiles_a: str,
    psmiles_b: str,
    *,
    dp: int,
    generate_3d: bool = True,
    random_seed: int = 2026,
    add_hydrogens: bool = True,
    chain_id: str = "A",
) -> MolecularSystem:
    """Build A-B-A-B-... with ``dp`` total repeat units, beginning with A."""
    _validate_dp(dp)
    identities = tuple("A" if index % 2 == 0 else "B" for index in range(dp))
    return build_polymer_from_sequence(
        {"A": psmiles_a, "B": psmiles_b},
        PolymerSequence(
            identities,
            {"strategy": "alternating", "starts_with": "A"},
        ),
        polymer_type="alternating_copolymer",
        generate_3d=generate_3d,
        random_seed=random_seed,
        add_hydrogens=add_hydrogens,
        chain_id=chain_id,
    )


def build_block_copolymer(
    blocks: Sequence[tuple[str, int]],
    *,
    generate_3d: bool = True,
    random_seed: int = 2026,
    add_hydrogens: bool = True,
    chain_id: str = "A",
) -> MolecularSystem:
    """Build a linear polymer from any number of ordered PSMILES/count blocks."""
    if not blocks:
        raise PolymerBuildError("At least one polymer block is required")
    definitions: dict[str, str] = {}
    labels_by_psmiles: dict[str, str] = {}
    identities: list[str] = []
    block_metadata: list[dict[str, Any]] = []
    for block_index, block in enumerate(blocks):
        if not isinstance(block, (tuple, list)) or len(block) != 2:
            raise PolymerBuildError("Each block must be a (psmiles, repeat_count) pair")
        psmiles, count = block
        _validate_dp(count, name=f"Block {block_index} repeat count")
        if not isinstance(psmiles, str) or not psmiles:
            raise PolymerBuildError("Each block PSMILES must be a non-empty string")
        if psmiles not in labels_by_psmiles:
            label = _default_repeat_label(len(labels_by_psmiles))
            labels_by_psmiles[psmiles] = label
            definitions[label] = psmiles
        label = labels_by_psmiles[psmiles]
        identities.extend([label] * count)
        block_metadata.append({"repeat_unit_type": label, "count": count})
    return build_polymer_from_sequence(
        definitions,
        PolymerSequence(
            tuple(identities), {"strategy": "block", "blocks": block_metadata}
        ),
        polymer_type="block_copolymer",
        generate_3d=generate_3d,
        random_seed=random_seed,
        add_hydrogens=add_hydrogens,
        chain_id=chain_id,
    )


def build_random_copolymer(
    repeat_units: Mapping[str, str | RepeatUnit],
    *,
    dp: int,
    fractions: Mapping[str, float],
    sequence_seed: int = 2026,
    generate_3d: bool = True,
    random_seed: int = 2026,
    add_hydrogens: bool = True,
    chain_id: str = "A",
) -> MolecularSystem:
    """Build a random linear copolymer using largest-remainder allocation.

    Fractions must be non-negative and sum to one. Integer counts use the
    largest-remainder method, with repeat-unit insertion order breaking ties.
    Only a local ``random.Random(sequence_seed)`` instance shuffles the sequence.
    """
    _validate_dp(dp)
    if not isinstance(sequence_seed, int) or isinstance(sequence_seed, bool):
        raise PolymerBuildError("sequence_seed must be an integer")
    counts = _allocate_composition_counts(repeat_units, fractions, dp)
    identities = [
        identity for identity in repeat_units for _ in range(counts[identity])
    ]
    random.Random(sequence_seed).shuffle(identities)
    return build_polymer_from_sequence(
        repeat_units,
        PolymerSequence(
            tuple(identities),
            {
                "strategy": "random",
                "sequence_seed": sequence_seed,
                "requested_fractions": dict(fractions),
                "allocated_counts": counts,
                "allocation_method": "largest_remainder",
            },
        ),
        polymer_type="random_copolymer",
        generate_3d=generate_3d,
        random_seed=random_seed,
        add_hydrogens=add_hydrogens,
        chain_id=chain_id,
    )


def _parse_repeat_unit_library(
    definitions: Mapping[str, str | RepeatUnit],
) -> dict[str, RepeatUnit]:
    if not definitions:
        raise PolymerBuildError("At least one repeat-unit definition is required")
    library: dict[str, RepeatUnit] = {}
    for identity, definition in definitions.items():
        if not isinstance(identity, str) or not identity:
            raise PolymerBuildError("Repeat-unit identities must be non-empty strings")
        if isinstance(definition, RepeatUnit):
            repeat = definition
        elif isinstance(definition, str):
            repeat = parse_psmiles(definition)
        else:
            raise PolymerBuildError(
                f"Repeat-unit definition {identity!r} must be PSMILES or RepeatUnit"
            )
        _validate_attachment_chemistry(repeat)
        library[identity] = repeat
    return library


def _validate_coordinate_options(
    generate_3d: bool,
    coordinate_method: str,
    add_hydrogens: bool,
    template_seed: int | None,
    assembly_seed: int | None,
) -> None:
    if coordinate_method not in {"etkdg", "local_templates", "graph_only"}:
        raise PolymerBuildError(
            "coordinate_method must be 'etkdg', 'local_templates' or 'graph_only'"
        )
    if coordinate_method == "graph_only" and generate_3d:
        raise PolymerBuildError("graph_only requires generate_3d=False")
    if coordinate_method == "local_templates" and not generate_3d:
        raise PolymerBuildError(
            "coordinate_method='local_templates' conflicts with generate_3d=False"
        )
    if coordinate_method == "local_templates" and not add_hydrogens:
        raise PolymerBuildError(
            "local-template construction currently requires explicit hydrogens"
        )
    for name, seed in (
        ("template_seed", template_seed),
        ("assembly_seed", assembly_seed),
    ):
        if seed is not None and (not isinstance(seed, int) or isinstance(seed, bool)):
            raise PolymerBuildError(f"{name} must be an integer or None")


def _validate_dp(dp: int, *, name: str = "Degree of polymerization") -> None:
    if not isinstance(dp, int) or isinstance(dp, bool) or dp < 1:
        raise PolymerBuildError(f"{name} must be an integer >= 1")


def _validate_build_options(random_seed: int, chain_id: str, polymer_type: str) -> None:
    if not isinstance(random_seed, int) or isinstance(random_seed, bool):
        raise PolymerBuildError("random_seed must be an integer")
    if not isinstance(chain_id, str) or not chain_id:
        raise PolymerBuildError("chain_id must be a non-empty string")
    if not isinstance(polymer_type, str) or not polymer_type:
        raise PolymerBuildError("polymer_type must be a non-empty string")


def _validate_attachment_chemistry(repeat_unit: RepeatUnit) -> None:
    for point in repeat_unit.attachment_points:
        if point.bond_type != Chem.BondType.SINGLE or point.bond_order != 1.0:
            raise InvalidRepeatUnitError(
                "Phase 3.5 supports single-bond polymer attachment points only; "
                f"the {point.role} attachment has order {point.bond_order}"
            )


def _assemble_heavy_atom_graph(
    repeat_units: Sequence[RepeatUnit],
    repeat_unit_types: Sequence[str],
    chain_id: str,
    *,
    stereochemical_sequence: StereochemicalSequence | None,
) -> tuple[Chem.Mol, list[dict[int, int]], list[int]]:
    editable = Chem.RWMol()
    unit_atom_maps: list[dict[int, int]] = []
    stereo_atom_indices: list[int] = []
    for repeat_index, (repeat, repeat_type) in enumerate(
        zip(repeat_units, repeat_unit_types, strict=True)
    ):
        source = repeat.mol
        atom_map: dict[int, int] = {}
        stereo_state = (
            stereochemical_sequence.states[repeat_index]
            if stereochemical_sequence is not None
            else None
        )
        stereo_source_index = (
            require_controllable_stereocenter(repeat).atom_index
            if stereochemical_sequence is not None
            else None
        )
        for atom in source.GetAtoms():
            if atom.GetAtomicNum() == 0:
                continue
            source_index = atom.GetIdx()
            copied_atom = Chem.Atom(atom)
            copied_atom.SetAtomMapNum(0)
            copied_atom.SetProp(_CHAIN_ID_PROPERTY, chain_id)
            copied_atom.SetIntProp(_REPEAT_INDEX_PROPERTY, repeat_index)
            copied_atom.SetProp(_REPEAT_TYPE_PROPERTY, repeat_type)
            copied_atom.SetIntProp(_SOURCE_INDEX_PROPERTY, source_index)
            if stereo_state is not None:
                copied_atom.SetProp(_STEREO_STATE_PROPERTY, stereo_state)
            atom_map[source_index] = editable.AddAtom(copied_atom)
            if source_index == stereo_source_index:
                copied_atom_index = atom_map[source_index]
                editable.GetAtomWithIdx(copied_atom_index).SetBoolProp(
                    _CONTROLLED_CENTER_PROPERTY, True
                )
                stereo_atom_indices.append(copied_atom_index)
        for bond in source.GetBonds():
            begin = bond.GetBeginAtomIdx()
            end = bond.GetEndAtomIdx()
            if begin not in atom_map or end not in atom_map:
                continue
            editable.AddBond(atom_map[begin], atom_map[end], bond.GetBondType())
            copied_bond = editable.GetBondBetweenAtoms(atom_map[begin], atom_map[end])
            copied_bond.SetIsAromatic(bond.GetIsAromatic())
        unit_atom_maps.append(atom_map)

    for repeat_index in range(len(repeat_units) - 1):
        tail = unit_atom_maps[repeat_index][
            repeat_units[repeat_index].tail.neighbor_atom_index
        ]
        head = unit_atom_maps[repeat_index + 1][
            repeat_units[repeat_index + 1].head.neighbor_atom_index
        ]
        if editable.GetBondBetweenAtoms(tail, head) is not None:
            raise PolymerBuildError("Polymerization would create a duplicate bond")
        editable.AddBond(tail, head, Chem.BondType.SINGLE)
    return editable.GetMol(), unit_atom_maps, stereo_atom_indices


def _annotate_generated_hydrogens(mol: Chem.Mol) -> None:
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1 or atom.HasProp(_SOURCE_INDEX_PROPERTY):
            continue
        neighbors = atom.GetNeighbors()
        if len(neighbors) != 1:
            raise PolymerBuildError(
                "A generated hydrogen must have one bonded neighbor"
            )
        parent = neighbors[0]
        atom.SetProp(_CHAIN_ID_PROPERTY, parent.GetProp(_CHAIN_ID_PROPERTY))
        atom.SetIntProp(
            _REPEAT_INDEX_PROPERTY, parent.GetIntProp(_REPEAT_INDEX_PROPERTY)
        )
        atom.SetProp(_REPEAT_TYPE_PROPERTY, parent.GetProp(_REPEAT_TYPE_PROPERTY))
        if parent.HasProp(_STEREO_STATE_PROPERTY):
            atom.SetProp(_STEREO_STATE_PROPERTY, parent.GetProp(_STEREO_STATE_PROPERTY))
        if parent.HasProp("_island_end_group_role"):
            atom.SetProp(
                "_island_end_group_role", parent.GetProp("_island_end_group_role")
            )
        atom.SetBoolProp(_GENERATED_HYDROGEN_PROPERTY, True)


def _generate_coordinates(
    mol: Chem.Mol,
    *,
    generate_3d: bool,
    random_seed: int,
    coordinate_method: str,
) -> str:
    if coordinate_method == "graph_only":
        # The conversion adapter requires a conformer while copying topology.
        # This temporary buffer is discarded immediately after conversion.
        mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()))
        return "graph_only"
    if coordinate_method == "local_templates":
        conformer = Chem.Conformer(mol.GetNumAtoms())
        conformer.Set3D(True)
        for index in range(mol.GetNumAtoms()):
            conformer.SetAtomPosition(index, (0.0, 0.0, 0.0))
        mol.AddConformer(conformer, assignId=True)
        return "pending_local_templates"
    if generate_3d:
        parameters = AllChem.ETKDGv3()
        parameters.randomSeed = random_seed
        try:
            embedding_status = AllChem.EmbedMolecule(mol, parameters)
        except Exception as error:
            raise EmbeddingError("RDKit failed to embed the linear polymer") from error
        if embedding_status != 0:
            raise EmbeddingError("RDKit failed to embed the linear polymer")
        return "rdkit_etkdg_v3_initial_conformation"
    rdDepictor.Compute2DCoords(mol)
    return "rdkit_2d"


def _transfer_atom_provenance(
    system: MolecularSystem,
    mol: Chem.Mol,
    rdkit_index_to_site_id: dict[int, int],
) -> None:
    for atom in mol.GetAtoms():
        metadata: dict[str, Any] = {
            "chain_id": atom.GetProp(_CHAIN_ID_PROPERTY),
            "repeat_unit_index": atom.GetIntProp(_REPEAT_INDEX_PROPERTY),
            "repeat_unit_type": atom.GetProp(_REPEAT_TYPE_PROPERTY),
        }
        if atom.HasProp(_SOURCE_INDEX_PROPERTY):
            metadata["source_repeat_atom_index"] = atom.GetIntProp(
                _SOURCE_INDEX_PROPERTY
            )
        if atom.HasProp(_GENERATED_HYDROGEN_PROPERTY):
            metadata["generated_hydrogen"] = atom.GetBoolProp(
                _GENERATED_HYDROGEN_PROPERTY
            )
        if atom.HasProp(_STEREO_STATE_PROPERTY):
            metadata["repeat_unit_stereochemical_state"] = atom.GetProp(
                _STEREO_STATE_PROPERTY
            )
        if atom.HasProp(_CONTROLLED_CENTER_PROPERTY):
            metadata["controllable_stereocenter"] = atom.GetBoolProp(
                _CONTROLLED_CENTER_PROPERTY
            )
        if atom.HasProp("_island_end_group_role"):
            metadata["end_group_role"] = atom.GetProp("_island_end_group_role")
            if atom.HasProp("_island_end_group_source_index"):
                metadata["source_end_group_atom_index"] = atom.GetIntProp(
                    "_island_end_group_source_index"
                )
        site_id = rdkit_index_to_site_id[atom.GetIdx()]
        system.topology.get_site(site_id).metadata.update(metadata)


def _allocate_composition_counts(
    repeat_units: Mapping[str, str | RepeatUnit],
    fractions: Mapping[str, float],
    dp: int,
) -> dict[str, int]:
    if not repeat_units:
        raise PolymerBuildError("At least one repeat-unit definition is required")
    if set(fractions) != set(repeat_units):
        raise PolymerBuildError(
            "Fraction labels must exactly match repeat-unit definition labels"
        )
    values: dict[str, float] = {}
    for identity in repeat_units:
        value = fractions[identity]
        if not isinstance(value, Real) or isinstance(value, bool) or value < 0:
            raise PolymerBuildError("Copolymer fractions must be non-negative numbers")
        values[identity] = float(value)
    if not math.isclose(sum(values.values()), 1.0, rel_tol=0.0, abs_tol=1e-12):
        raise PolymerBuildError("Copolymer fractions must sum to 1.0")

    raw_counts = {identity: values[identity] * dp for identity in repeat_units}
    counts = {identity: math.floor(raw_counts[identity]) for identity in repeat_units}
    remaining = dp - sum(counts.values())
    ranked = sorted(
        repeat_units,
        key=lambda identity: raw_counts[identity] - counts[identity],
        reverse=True,
    )
    for identity in ranked[:remaining]:
        counts[identity] += 1
    return counts


def _default_repeat_label(index: int) -> str:
    if index < 26:
        return chr(ord("A") + index)
    return f"R{index + 1}"


def _attach_end_groups(polymer, head, tail, head_group, tail_group, chain_id):
    editable = Chem.RWMol(polymer)
    for role, parent, smiles in (
        ("head", head, head_group),
        ("tail", tail, tail_group),
    ):
        if smiles is None:
            continue
        if type(smiles) is not str:
            raise PolymerBuildError(
                "End group must be a single-attachment SMILES string"
            )
        cap = Chem.MolFromSmiles(smiles)
        if cap is None or len(Chem.GetMolFrags(cap)) != 1:
            raise PolymerBuildError("Invalid or disconnected end group")
        dummy = [a for a in cap.GetAtoms() if a.GetAtomicNum() == 0]
        if len(dummy) != 1 or dummy[0].GetDegree() != 1:
            raise PolymerBuildError(
                "End group requires exactly one degree-one attachment placeholder"
            )
        endpoint = dummy[0].GetNeighbors()[0].GetIdx()
        if (
            cap.GetBondBetweenAtoms(dummy[0].GetIdx(), endpoint).GetBondType()
            != Chem.BondType.SINGLE
        ):
            raise PolymerBuildError("End group requires a single attachment bond")
        mapping = {}
        for atom in cap.GetAtoms():
            if atom.GetAtomicNum() == 0:
                continue
            copied = Chem.Atom(atom)
            copied.SetAtomMapNum(0)
            copied.SetProp(_CHAIN_ID_PROPERTY, chain_id)
            copied.SetIntProp(_REPEAT_INDEX_PROPERTY, -1)
            copied.SetProp(_REPEAT_TYPE_PROPERTY, "end_group:" + role)
            copied.SetProp("_island_end_group_role", role)
            copied.SetIntProp("_island_end_group_source_index", atom.GetIdx())
            mapping[atom.GetIdx()] = editable.AddAtom(copied)
        for bond in cap.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if i in mapping and j in mapping:
                editable.AddBond(mapping[i], mapping[j], bond.GetBondType())
                editable.GetBondBetweenAtoms(mapping[i], mapping[j]).SetIsAromatic(
                    bond.GetIsAromatic()
                )
        editable.AddBond(parent, mapping[endpoint], Chem.BondType.SINGLE)
        mapping[dummy[0].GetIdx()] = parent
        transfer_stereo(editable, cap, mapping)
    return editable.GetMol()


def _transfer_repeat_stereo(polymer, units, maps):
    for n, (unit, atom_map) in enumerate(zip(units, maps, strict=True)):
        mapping = dict(atom_map)
        for point, step in ((unit.head, -1), (unit.tail, 1)):
            neighbor = n + step
            if 0 <= neighbor < len(units):
                other = units[neighbor].tail if step == -1 else units[neighbor].head
                replacement = maps[neighbor][other.neighbor_atom_index]
            else:
                parent = polymer.GetAtomWithIdx(mapping[point.neighbor_atom_index])
                replacement = next(
                    (
                        a.GetIdx()
                        for a in parent.GetNeighbors()
                        if a.HasProp("_island_end_group_role")
                        and a.GetProp("_island_end_group_role") == point.role
                    ),
                    -1,
                )
            mapping[point.dummy_atom_index] = replacement
        fragment = Chem.Mol(unit.mol)
        Chem.SetBondStereoFromDirections(fragment)
        transfer_stereo(polymer, fragment, mapping)
