"""Actual terminal chemistry and explicitly separate cap experiments."""

from copy import deepcopy

import pytest
from rdkit import Chem

from island.forcefields.chemical_gaps import input_graph
from island.forcefields.polymer_context import polymer_context
from island.workflows.recipe_caps import compare_end_groups


def carbamates(graph):
    return [
        m
        for m in polymer_context(graph)["motifs"]
        if m["motif"] == "carbamate_connection"
    ]


@pytest.mark.parametrize(
    "smiles,state",
    [
        ("CNC(=O)O", "neutral_carbamic_acid"),
        ("COC(=O)Nc1ccccc1", "carbamate_ester"),
        ("CNC(=O)[O-]", "carbamate_anion"),
        ("C[NH2+]C(=O)O", "other_carbamate_environment"),
        ("CNC(=O)OO", "other_carbamate_environment"),
        ("CNC(=O)OC(=O)C", "carbamic_anhydride"),
    ],
)
def test_chemistry_is_independent_of_h_representation_and_order(smiles, state):
    mol = Chem.MolFromSmiles(smiles)
    for graph in (
        mol,
        Chem.AddHs(mol),
        Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms())))),
    ):
        (motif,) = carbamates(graph)
        assert motif["carbamate_state"] == state
        assert motif["oxygen_terminal_attachments"] == []
        assert polymer_context(graph)["terminations"] == []
        assert motif["parameter_support"] == "not_inferred_from_structure"


@pytest.mark.parametrize(
    "psmiles,end", [("*OC(=O)NCC*", "head"), ("*CCNC(=O)O*", "tail")]
)
def test_actual_H_cap_creates_acid_only_at_corresponding_oxygen(psmiles, end):
    spec = {"psmiles": psmiles, "dp": 3, "end_groups": [None, None]}
    original = deepcopy(spec)
    graph = input_graph(spec)
    acids = [
        m for m in carbamates(graph) if m["carbamate_state"] == "neutral_carbamic_acid"
    ]
    assert len(acids) == 1
    assert acids[0]["oxygen_terminal_attachments"] == [end + "_attachment"]
    cap = next(t for t in polymer_context(graph)["terminations"] if t["end"] == end)
    assert cap["declared_end_group"] is None
    assert cap["carbamate_oxygen_states"] == ["neutral_carbamic_acid"]
    separate = input_graph({**spec, "end_groups": ["*C", "*C"]})
    assert {m["carbamate_state"] for m in carbamates(separate)} == {"carbamate_ester"}
    assert spec == original


def test_pendant_acid_is_not_attributed_to_H_caps():
    graph = input_graph(
        {"psmiles": "*CC(NC(=O)O)C*", "dp": 2, "end_groups": [None, None]}
    )
    assert len(carbamates(graph)) == 2
    assert all(not m["oxygen_terminal_attachments"] for m in carbamates(graph))
    assert all(
        not t["carbamate_oxygen_states"] for t in polymer_context(graph)["terminations"]
    )


def recipe():
    return {
        "architecture": "homopolymer",
        "polymer": {
            "repeat_units": {"A": "*CC(C)CNC(=O)O*"},
            "dp": 2,
            "end_groups": [None, None],
        },
        "chains": 1,
        "forcefield": {"name": "opls", "profile": "opls-source-domains-v1"},
    }


def test_cap_comparison_keeps_original_failure_and_separate_success(tmp_path):
    original = recipe()
    before = deepcopy(original)
    result = compare_end_groups(original, {"methyl": ["*C", "*C"]}, tmp_path / "caps")
    a, b = [r["report"] for r in result["records"]]
    assert a["attempted"] == b["attempted"] == 1
    assert not a["all_checked_graphs_assigned"] and b["all_checked_graphs_assigned"]
    assert a["field_sha256"] == b["field_sha256"]
    assert a["recipe_sha256"] != b["recipe_sha256"]
    assert a["records"][0]["graph_sha256"] != b["records"][0]["graph_sha256"]
    assert original == before
    assert result["original_replaced"] is False
    assert result["coverage_gain"] == "not_assessed"
    assert result["md"] == result["physical_validation"] == "unmeasured"


@pytest.mark.parametrize(
    "variants",
    [{}, {"../escape": [None, None]}, {"original": [None, None]}, {"bad": [None]}],
)
def test_invalid_variant_does_not_create_partial_campaign(tmp_path, variants):
    with pytest.raises(ValueError):
        compare_end_groups(recipe(), variants, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_geometry_failure_is_recorded_by_shared_probe(tmp_path, monkeypatch):
    from scripts import benchmark_silicon

    def fail(case):
        raise ValueError("ETKDG failed to embed graph")

    monkeypatch.setattr(benchmark_silicon, "molecule", fail)
    row = benchmark_silicon.probe(
        {"case": "bad", "set": "test"}, "opls", None, tmp_path, "unused", {}
    )
    assert row["assignment"] == "failed" and row["md"] == "unmeasured"
    assert "geometry" in row["diagnostic"]["categories"]


def test_cap_attached_branch_cannot_silently_move(tmp_path):
    original = recipe()
    original["architecture"] = "branched"
    original["polymer"] = {
        "repeat_units": {"A": "*CC*"},
        "dp": 1,
        "end_groups": ["*CC", None],
        "branches": [{"anchor_site": 4, "psmiles": "*C"}],
    }
    with pytest.raises(ValueError, match="branch anchors"):
        compare_end_groups(original, {"shorter": ["*C", None]}, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_recipe_instance_with_null_components_is_accepted(tmp_path):
    from island.workflows.recipe_config import PolymerRecipe

    original = PolymerRecipe.from_dict(
        {
            "architecture": "homopolymer",
            "chains": 1,
            "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 1},
            "forcefield": {"name": "opls", "profile": "opls-source-domains-v1"},
        }
    )
    result = compare_end_groups(original, {"methyl": ["*C", "*C"]}, tmp_path / "caps")
    assert all(r["report"]["all_checked_graphs_assigned"] for r in result["records"])
