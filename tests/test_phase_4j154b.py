"""Native empty types and source-query candidates must not imply readiness."""

from copy import deepcopy

import pytest
from rdkit import Chem

from island.forcefields.emc_profiles import install
from island.forcefields.emc_typing_audit import trace_typing
from island.forcefields.opls_environment_audit import audit_interactions


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    path = tmp_path_factory.mktemp("j154b") / "field"
    install("opls-source-domains-v1", path)
    return path


def trace(field, tmp_path, smiles):
    return trace_typing(
        Chem.MolFromSmiles(smiles), "opls", tmp_path / "trace", field_dir=field
    )


def test_native_bound_empty_type_is_not_complete(field, tmp_path):
    row = trace(field, tmp_path, "CN1CCOC1=O")
    assert any(a["type"] == ">empty<" for a in row["atoms"])
    assert not row["typed_complete"]
    assert row["untyped_sites"]
    result = audit_interactions(row, field / "opls/2024/opls-aa.prm")
    assert not result["typed_complete_against_mass_table"]
    assert any(p["status"] == "untyped" for p in result["proper_paths"])


@pytest.mark.parametrize(
    "smiles,fluorinated",
    [("COC", False), ("FC(F)(F)OC(F)(F)F", True), ("FC(F)(F)Oc1ccccc1", True)],
)
def test_actual_ether_environments_and_latent_propers(
    field, tmp_path, smiles, fluorinated
):
    row = trace(field, tmp_path, smiles)
    result = audit_interactions(row, field / "opls/2024/opls-aa.prm")
    assert result["typed_complete_against_mass_table"]
    assert len(result["ether_environments"]) == 1
    assert result["ether_environments"][0]["fluorinated"] == fluorinated
    assert result["native_resolution_parity"] == "unverified_candidates_only"
    assert result["assignment_and_md"] == "not_assessed_by_source_query"
    paths = [tuple(p["indices"]) for p in result["proper_paths"]]
    assert len(paths) == len(set(paths))
    assert all(len(set(p)) == 4 and p <= p[::-1] for p in paths)
    if fluorinated:
        assert any(
            p["status"] == "no_candidate_in_inspected_tables"
            for p in result["proper_paths"]
        )
    else:
        assert all(p["source_candidates"] for p in result["proper_paths"])


def test_ester_oxygen_not_classed_as_ether_and_centres_not_claimed_as_impropers(
    field, tmp_path
):
    row = trace(field, tmp_path, "COC(=O)NC")
    result = audit_interactions(row, field / "opls/2024/opls-aa.prm")
    assert not result["ether_environments"]
    assert result["three_neighbor_centres"]
    assert "not required or missing native impropers" in result["improper_scope"]
    bad = deepcopy(row)
    bad["field_sha256"]["opls/2024/opls-aa.prm"] = "wrong"
    with pytest.raises(ValueError, match="hashes"):
        audit_interactions(bad, field / "opls/2024/opls-aa.prm")
    bad = deepcopy(row)
    bad["bonds"].append(bad["bonds"][0])
    with pytest.raises(ValueError, match="duplicate"):
        audit_interactions(bad, field / "opls/2024/opls-aa.prm")
