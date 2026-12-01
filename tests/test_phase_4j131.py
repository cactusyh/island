from pathlib import Path

import pytest

from island.forcefields import opls_imide_fit
from island.forcefields.emc_profiles import install
from island.workflows.recipe_config import RecipeForceField
from scripts.validate_j131_matrix import network


def test_cumulative_field_is_exact_composition(tmp_path):
    profile = "opls-polymer-research-j131"
    RecipeForceField(name="opls", profile=profile)
    parent = tmp_path / "parent"
    combined = tmp_path / "combined"
    m = install("opls-cyclic-aryl-ether-v1", parent)
    n = install(profile, combined)
    names = [row["profile"] for row in n["research_extensions"]]
    assert names == ["opls-fluoro-bridge-v1", "opls-cyclic-aryl-ether-v1", profile]
    assert n["parent_installed"] == m["installed"]
    prefix = Path("opls/2024")
    for name in ("opls-aa.top", "opls-aa.define"):
        assert (parent / prefix / name).read_bytes() == (
            combined / prefix / name
        ).read_bytes()
    prm = prefix / "opls-aa.prm"
    assert (combined / prm).read_text() == opls_imide_fit.parameters(
        (parent / prm).read_text(), models=("dm", "pa")
    )


@pytest.mark.parametrize("name,rank", [("finite", 0), ("winding", 1)])
def test_reconstruct_shared_network(name, rank):
    _, mol, xyz, box, stats = network(name)
    assert stats["crosslinks"] == 6
    assert stats["largest_component_atom_fraction"] == 1
    assert stats["monomer_cycle_rank"] == 1
    assert stats["winding_rank"] == rank
    assert xyz.shape == (mol.GetNumAtoms(), 3) and all(box > 0)
