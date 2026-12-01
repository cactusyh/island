import pytest
from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_cyclic_aryl_ether import PROFILE
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    target = tmp_path_factory.mktemp("ether") / "fields"
    manifest = install(PROFILE, target)
    key = "opls/2024/opls-aa.prm"
    assert manifest["installed"][key] == manifest["parent_installed"][key]
    return target


@pytest.mark.parametrize(
    "smiles, alpha_charge",
    [
        ("c1ccc2c(c1)CCO2", 0.14),
        ("C[C@H]1Cc2ccccc2O1", 0.17),
        ("C[C@@H]1Cc2ccccc2O1", 0.17),
    ],
)
def test_native_cyclic_ether_increments(field, smiles, alpha_charge):
    result = assign_polymer_parameters(
        Chem.MolFromSmiles(smiles), "opls", field_dir=field
    )
    atoms = typed_atoms(result).values()
    assert sum(q for _, q in atoms) == pytest.approx(0)
    assert [q for t, q in atoms if t == "c4oe"] == pytest.approx([alpha_charge])
    assert [q for t, q in atoms if t == "o2e"] == pytest.approx([-0.285])


def test_repeat_junctions(field):
    result = assign_polymer_parameters("*C1Oc2ccccc2C1*", "opls", dp=4, field_dir=field)
    assert sum(t == "c4oe" for t, _ in typed_atoms(result).values()) == 4
