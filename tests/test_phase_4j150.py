import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_silyl_ether import with_parameters
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    path = tmp_path_factory.mktemp("silyl") / "field"
    install("opls-silyl-ether-research-v1", path)
    return path


@pytest.mark.parametrize(
    "smiles",
    ["CO[Si](C)(C)C", "CCO[Si](C)(C)C", "CCCO[Si](C)(C)C", "CC(C)O[Si](C)(C)C"],
)
def test_complete_neutral_scoped_model(field, smiles):
    a = assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)
    atoms = list(typed_atoms(a).values())
    assert sum(q for _, q in atoms) == pytest.approx(0, abs=1e-8)
    assert sum(t == "o2tms" for t, _ in atoms) == 1


@pytest.mark.parametrize(
    "smiles",
    [
        "CO[Si](C)(C)O[Si](C)(C)C",
        "C=C[Si](C)(C)O[Si](C)(C)C",
        "CO[Si](C)(C)CC",
        "CC(C)(C)O[Si](C)(C)C",
        "FC(F)O[Si](C)(C)C",
    ],
)
def test_unvalidated_silicon_junctions_remain_rejected(field, smiles):
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)


def test_nonfinite_diagnostic_coefficients_rejected():
    with pytest.raises(ValueError, match="Finite"):
        with_parameters("", float("nan"), [0] * 5)
