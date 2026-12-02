"""Source equations, closed chemical domains, graph identity and recipe routing."""

from copy import deepcopy
from math import cos, pi

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.oplsaa import pfpe_parameters as p
from island.forcefields.pfpe import assign_pfpe, atom_types, interaction_inventory
from island.workflows.recipe_config import PolymerRecipe, RecipeForceField
from island.workflows.recipe_preflight import preflight_recipe
from scripts.check_pfpe_transfer import si_energy


@pytest.mark.parametrize("key", p.TORSIONS)
def test_full_signed_torsion_scan_including_constant(key):
    v, f = p.TORSIONS[key]
    for phi in np.linspace(-pi, pi, 721):
        source = v[0] / 2 + sum(
            v[n] / 2 * (1 + (-1) ** (n + 1) * cos(n * phi - f[n - 1] * pi / 180))
            for n in range(1, 5)
        )
        exported = sum(
            k * (1 + cos(n * phi - d * pi / 180)) for k, n, d in p.fourier_terms(key)
        )
        assert exported == pytest.approx(source, abs=1e-12)


@pytest.mark.parametrize(
    "smiles",
    [
        "FC(F)(F)OC(F)(F)F",
        "FC(F)(F)OC(F)(F)OC(F)(F)F",
        "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F",
        "FC(F)(F)OC(F)(C(F)(F)F)C(F)(F)OC(F)(F)F",
        "OCC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)CO",
    ],
)
def test_graph_permutation_translation_and_no_charge_repair(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=2026) == 0
    before = Chem.MolToMolBlock(mol)
    a = assign_polymer_parameters(mol, "opls", backend="pfpe")
    assert Chem.MolToMolBlock(mol) == before
    order = list(reversed(range(mol.GetNumAtoms())))
    reverse = Chem.RenumberAtoms(mol, order)
    b = assign_pfpe(reverse)
    assert a.provenance["atom_types"] == b.provenance["atom_types"][::-1]
    e = si_energy(mol, mol.GetConformer().GetPositions())
    assert si_energy(reverse, reverse.GetConformer().GetPositions()) == pytest.approx(
        e, abs=1e-10
    )
    assert si_energy(
        mol, mol.GetConformer().GetPositions() + [10, 20, -30]
    ) == pytest.approx(e, abs=1e-10)
    assert sum(p.ATOMS[t][2] for t in a.provenance["atom_types"]) == pytest.approx(
        0, abs=1e-12
    )
    assert len(a.site_to_atom_id) == mol.GetNumAtoms()
    assert not a.added_hydrogen_ids
    assert "shift yes tail no" in a.parameters
    assert "dihedral_style fourier" in a.parameters


@pytest.mark.parametrize(
    "smiles",
    [
        "COC(F)(F)F",
        "FC(F)(F)Oc1ccccc1",
        "FC(F)OC(F)(F)F",
        "O=C(O)C(F)(F)OC(F)(F)F",
        "FC1(F)OC(F)(F)OC1(F)F",
        "FC(F)(F)OOC(F)(F)F",
        "FC(F)(F)OC(F)(F)[C-](F)F",
        "FC(F)(F)OC(F)(F)[Si](F)(F)F",
        "FC(F)(F)F",
        "FC(F)(F)OC(F)(F)F.CC",
    ],
)
def test_unsupported_domains_fail_closed(smiles):
    with pytest.raises(ForceFieldError):
        assign_pfpe(Chem.MolFromSmiles(smiles))


def test_typed_atoms_do_not_hide_missing_proper():
    mol = Chem.AddHs(Chem.MolFromSmiles("FC(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"))
    types = atom_types(mol)
    assert len(types) == mol.GetNumAtoms()
    with pytest.raises(ForceFieldError, match="dihedral CF-CF-CF-CF"):
        interaction_inventory(mol, types)


def recipe(architecture="homopolymer"):
    polymer = {
        "repeat_units": {"A": "*OC(F)(F)C(F)(F)*"},
        "dp": 3,
        "end_groups": ["*C(F)(F)F", "*F"],
    }
    if architecture == "block":
        polymer.pop("dp")
        polymer["repeat_units"]["B"] = "*OC(F)(F)*"
        polymer["blocks"] = [["A", 2], ["B", 2]]
    if architecture == "branched":
        polymer["repeat_units"]["A"] = "*OC(F)C(F)(F)*"
        polymer["dp"] = 1
        polymer["branches"] = [{"anchor_site": 2, "psmiles": "*C(F)(F)F"}]
    return {
        "architecture": architecture,
        "polymer": polymer,
        "forcefield": {"name": "opls", "backend": "pfpe"},
    }


@pytest.mark.parametrize("architecture", ["homopolymer", "block", "branched"])
def test_recipe_actual_graph_preflight(tmp_path, architecture):
    payload = recipe(architecture)
    report = preflight_recipe(payload, tmp_path / "preflight")
    assert report["all_checked_graphs_assigned"], report
    assert report["records"][0]["md"] == "unmeasured"


def test_caps_are_never_silently_changed(tmp_path):
    payload = recipe()
    payload["polymer"]["end_groups"] = [None, None]
    before = deepcopy(payload)
    result = preflight_recipe(payload, tmp_path / "h-caps")
    assert not result["all_checked_graphs_assigned"]
    assert payload == before
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters("*OC(F)(F)C(F)(F)*", "opls", backend="pfpe", dp=3)
    a = assign_polymer_parameters(
        "*OC(F)(F)C(F)(F)*",
        "opls",
        backend="pfpe",
        dp=3,
        head_end_group="*C(F)(F)F",
        tail_end_group="*F",
    )
    assert len(a.site_groups) == 26


@pytest.mark.parametrize(
    "kwargs",
    [
        {"charge": "zero"},
        {"field_dir": "x"},
        {"cache_dir": "x"},
        {"emc_mode": "repeat"},
        {"atom_order": "island"},
        {"backend_timeout": 1},
        {"dp": 3},
    ],
)
def test_no_native_overrides_or_graph_caps(kwargs):
    with pytest.raises(ValueError):
        assign_polymer_parameters(
            Chem.MolFromSmiles("FC(F)(F)OC(F)(F)F"), "opls", backend="pfpe", **kwargs
        )


@pytest.mark.parametrize(
    "kwargs",
    [
        {"profile": "opls-source-domains-v1"},
        {"charge": "zero"},
        {"field_dir": "x"},
        {"fragment_radius": 11},
    ],
)
def test_recipe_rejects_conflicting_models(kwargs):
    with pytest.raises(ValueError):
        RecipeForceField("opls", backend="pfpe", **kwargs)


def test_no_reactive_network_claim():
    payload = recipe()
    payload["architecture"] = "crosslinked"
    with pytest.raises(ValueError, match="crosslinked"):
        PolymerRecipe.from_dict(payload)


def test_schema2_material_uses_the_same_backend(tmp_path):
    source = recipe()
    payload = {
        "schema": 2,
        "forcefield": source["forcefield"],
        "components": [
            {"name": "chain", "count": 1, "polymer": source["polymer"]},
            {"name": "zdol", "count": 1, "smiles": "OCC(F)(F)OC(F)(F)CO"},
        ],
    }
    report = preflight_recipe(payload, tmp_path / "material")
    assert report["all_checked_graphs_assigned"], report
    assert len(report["records"]) == 2


def test_zdol_typing_is_not_truncated_at_rdkit_default_match_limit():
    mol = Chem.AddHs(Chem.MolFromSmiles(".".join(["OCC(F)(F)OC(F)(F)CO"] * 501)))
    types = atom_types(mol)
    assert types.count("zdol_OH") == 1002
    assert types.count("zdol_CF2") == 1002
