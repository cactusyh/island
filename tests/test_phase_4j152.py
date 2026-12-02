import json
from copy import deepcopy
from pathlib import Path

import pytest
from rdkit import Chem

from island.epoxy.cure import CureConfig
from island.workflows.recipe_preflight import preflight_recipe, reaction_witnesses


@pytest.mark.parametrize(
    "architecture,polymer",
    [
        (
            "homopolymer",
            {"repeat_units": {"A": "*CC*"}, "dp": 2, "end_groups": ["*C", "*Br"]},
        ),
        (
            "block",
            {
                "repeat_units": {"A": "*CC*", "B": "*CO*"},
                "blocks": [["A", 2], ["B", 2]],
                "end_groups": [None, "*C"],
            },
        ),
        (
            "branched",
            {
                "repeat_units": {"A": "*CC*"},
                "dp": 2,
                "branches": [{"anchor_site": 2, "psmiles": "*CC"}],
                "end_groups": [None, None],
            },
        ),
    ],
)
def test_actual_architectures_assigned_without_md(tmp_path, architecture, polymer):
    recipe = {
        "architecture": architecture,
        "polymer": polymer,
        "chains": 1,
        "forcefield": {"name": "opls", "profile": "opls-source-domains-v1"},
    }
    before = deepcopy(recipe)
    result = preflight_recipe(recipe, tmp_path / "check")
    assert result["all_checked_graphs_assigned"], result
    assert result["attempted"] == 1
    assert result["records"][0]["polymer"] == polymer
    assert result["md"] == result["physical_validation"] == "unmeasured"
    assert result["packing"] == "unmeasured"
    assert recipe == before
    if architecture == "homopolymer":
        assert result["records"][0]["elements"]["Br"] == 1


def test_failed_gaff_silicon_does_not_hide_other_component(tmp_path):
    recipe = {
        "schema": 2,
        "components": [
            {"name": "silane", "smiles": "C[Si](C)(C)C", "count": 1},
            {"name": "methane", "smiles": "C", "count": 1},
        ],
        "forcefield": {"name": "gaff", "charge": "gasteiger"},
    }
    result = preflight_recipe(recipe, tmp_path / "gaff")
    assert result["status"] == "failed"
    assert result["attempted"] == 2 and result["assigned"] == 1
    assert [r["assignment"] for r in result["records"]] == ["failed", "passed"]
    assert result["records"][0]["elements"]["Si"] == 1
    assert result["records"][0]["failure"]["diagnostic"]


def test_ionic_mixture_checks_each_actual_charge_state(tmp_path):
    recipe = {
        "schema": 2,
        "components": [
            {"name": "anion", "smiles": "COP(=O)([O-])[O-]", "count": 1},
            {"name": "sodium", "smiles": "[Na+]", "count": 2},
        ],
        "forcefield": {"name": "opls", "profile": "opls-phosphate-ions-v1"},
    }
    result = preflight_recipe(recipe, tmp_path / "ions")
    assert result["all_checked_graphs_assigned"], result
    assert [r["formal_charge"] for r in result["records"]] == [-2, 1, 1]
    assert result["profile_manifest"]["profile"] == "opls-phosphate-ions-v1"


def test_custom_reaction_uses_actual_inputs_not_reference_monomers():
    cfg = CureConfig(epoxy_smiles="CC1CO1", hardener_smiles="CN")
    witnesses = reaction_witnesses(cfg, 173)
    smiles = [Chem.MolToSmiles(Chem.RemoveHs(m)) for _, m in witnesses]
    assert "CC1CO1" in smiles and "CN" in smiles
    assert any("single-addition" in name for name, _ in witnesses)
    assert all(m.GetNumAtoms() < 40 for _, m in witnesses)
    with pytest.raises(ValueError, match="limit"):
        reaction_witnesses(cfg, 173, limit=1)


def test_reference_library_obeys_same_witness_limit():
    with pytest.raises(ValueError, match="limit"):
        reaction_witnesses(CureConfig(), 173, limit=1)


def test_silicone_witnesses_do_not_claim_periodic_network_coverage(tmp_path):
    recipe = json.loads(
        Path(
            "examples/validation/silicone_disperse_functionality_pcff.json"
        ).read_text()
    )
    result = preflight_recipe(recipe, tmp_path / "reaction")
    assert result["all_checked_graphs_assigned"], result
    assert result["scope"] == "reaction_witnesses"
    assert result["actual_periodic_network"] == "unmeasured"
    assert result["attempted"] > 5
    assert result["md"] == "unmeasured"


def test_witness_limit_is_reported_as_failure_not_partial_success(tmp_path):
    recipe = json.loads(
        Path(
            "examples/validation/silicone_disperse_functionality_pcff.json"
        ).read_text()
    )
    result = preflight_recipe(recipe, tmp_path / "limited", witness_limit=1)
    assert result["status"] == "failed" and not result["all_checked_graphs_assigned"]
    assert result["failure_stage"] == "graphs"
