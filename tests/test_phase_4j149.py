import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("domains")
    for name, profile in (
        ("parent", "opls-methylphosphonate-v1"),
        ("new", "opls-source-domains-v1"),
    ):
        install(profile, root / name)
    return root


def test_native_numeric_tables_and_source_controls_unchanged(fields):
    for suffix in ("prm", "define"):
        path = f"opls/2024/opls-aa.{suffix}"
        assert (fields / "parent" / path).read_bytes() == (
            fields / "new" / path
        ).read_bytes()
    for smi in ("CSSC", "CN(C)C", "CC(=O)OC"):
        assigned = [
            assign_polymer_parameters(
                Chem.MolFromSmiles(smi), "opls", field_dir=fields / name
            )
            for name in ("parent", "new")
        ]
        assert typed_atoms(assigned[0]) == typed_atoms(assigned[1])


@pytest.mark.parametrize(
    "smiles,alpha_charge", [("CCSSCC", 0.0975), ("CC(C)SSC(C)C", 0.1575)]
)
def test_disulfide_source_atom_charges(fields, smiles, alpha_charge):
    a = assign_polymer_parameters(
        Chem.MolFromSmiles(smiles), "opls", field_dir=fields / "new"
    )
    atoms = typed_atoms(a).values()
    assert {q for t, q in atoms if t == "c4s"} == {alpha_charge}
    assert {q for t, q in atoms if t == "s2"} == {-0.2175}
    assert sum(q for _, q in atoms) == pytest.approx(0, abs=1e-8)


@pytest.mark.parametrize(
    "smiles", ["C1CC[NH2+]CC1", "CN1C(=O)CCC1", "CN1CCOCC1", "c1ccccc1SSc1ccccc1"]
)
def test_unsupported_chemical_states_and_junctions_remain_rejected(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(
            Chem.MolFromSmiles(smiles), "opls", field_dir=fields / "new"
        )
