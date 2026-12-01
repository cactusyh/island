import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_fluoro_bridge import PROFILE, V3
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    directory = tmp_path_factory.mktemp("bridge") / "field"
    install(PROFILE, directory)
    return directory


@pytest.mark.parametrize(
    "s", ["FC(F)(F)C(c1ccccc1)C(F)(F)F", "FC(F)(F)C(c1ccccc1)(c1ccccc1)C(F)(F)F"]
)
def test_scoped_cf3_rotor(s, field):
    a = assign_polymer_parameters(Chem.MolFromSmiles(s), "opls", field_dir=field)
    types = typed_atoms(a)
    assert sum(t == "f1bridge" for t, q in types.values()) == 6
    assert abs(sum(q for t, q in types.values())) < 1e-6
    row = next(
        l
        for l in a.parameters.splitlines()
        if l.startswith("dihedral_coeff") and "c3a,c4,c4,f1bridge" in l
    )
    # EMC multi/harmonic coefficients for V3/2*(1+cos(3phi)).
    assert list(map(float, row.split("#")[0].split()[2:])) == pytest.approx(
        [V3 / 2, -3 * V3 / 2, 0, 2 * V3, 0], abs=1e-5
    )


@pytest.mark.parametrize(
    "smiles", ["FC(F)(F)Cc1ccccc1", "FC(F)(F)C(c1ccccc1)(c1ccccc1)c1ccccc1"]
)
def test_unqualified_bridges_remain_errors(field, smiles):
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)
