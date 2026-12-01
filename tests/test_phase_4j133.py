from pathlib import Path

import pytest

from island.epoxy.chemistry import monomer
from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.emc_profiles import install
from island.forcefields.opls_bromo_aryl_ether import PARENT, PROFILE, depth
from island.workflows.recipe_config import RecipeForceField


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    root = tmp_path_factory.mktemp("para-bromo")
    before = install(PARENT, root / "parent")
    after = install(PROFILE, root / "field")
    assert after["parent_installed"] == before["installed"]
    prm = Path("opls/2024/opls-aa.prm")
    assert (root / "field" / prm).read_text() == depth(
        (root / "parent" / prm).read_text()
    )
    return root / "field"


def test_source_transfer_available_in_recipe(field):
    RecipeForceField(name="opls", profile=PROFILE)
    a = assign_emc_graph(monomer("COc1ccc(Br)cc1", 173), "opls", field_dir=field)
    assert "br1a" in a.data


@pytest.mark.parametrize(
    "smiles", ["COc1cccc(Br)c1", "CC(=O)Oc1ccc(Br)cc1", "COc1ccc(Br)c(F)c1"]
)
def test_out_of_domain_ring_stays_untyped(field, smiles):
    with pytest.raises(ForceFieldError, match="Missing rules"):
        assign_emc_graph(monomer(smiles, 173), "opls", field_dir=field)
