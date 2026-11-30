"""N-H ring transfer is explicit and must never unlock N-substituted imides."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j117")
    for v in ("v7", "v8"):
        install("opls-polymer-" + v, root / v)
    return root


def assign(fields, mol, version="v8"):
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / version, backend_timeout=15
    )


@pytest.mark.parametrize(
    "smiles",
    ["O=C1CCC(=O)N1", "CC1CC(=O)NC1=O", "CC1(C)CC(=O)NC1=O", "CCC1C(CC)C(=O)NC1=O"],
)
def test_saturated_NH_imide_source_and_permutation(fields, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    actual = typed_atoms(assign(fields, mol))
    for atom in mol.GetAtoms():
        kind, q = actual[atom.GetIdx()]
        if kind in ("n3im1", "c3oim", "o1=", "h1n"):
            assert q == pytest.approx(
                {"n3im1": -0.49, "c3oim": 0.42, "o1=": -0.42, "h1n": 0.37}[kind],
                abs=1e-6,
            )
        if kind == "c4" and any(
            actual[n.GetIdx()][0] == "c3oim" for n in atom.GetNeighbors()
        ):
            nH = sum(n.GetAtomicNum() == 1 for n in atom.GetNeighbors())
            assert q == pytest.approx(0.06 - 0.06 * nH, abs=1e-6)
    assert sum(q for _, q in actual.values()) == pytest.approx(0, abs=1e-6)
    order = list(reversed(range(mol.GetNumAtoms())))
    assert actual == {
        order[i]: v
        for i, v in typed_atoms(assign(fields, Chem.RenumberAtoms(mol, order))).items()
    }
    with pytest.raises(ForceFieldError):
        assign(fields, mol, "v7")


@pytest.mark.parametrize(
    "smiles",
    [
        "CN1C(=O)CCC1=O",
        "O=C1CCC(=O)N1c1ccccc1",
        "O=C1NC(=O)c2ccccc12",
        "O=C1N(c2ccccc2)C(=O)c2ccccc21",
        "O=C1C=CC(=O)N1",
        "O=C1CCCC(=O)N1",
        "O=C1C(F)CC(=O)N1",
    ],
)
def test_no_unsupported_substitution_ring_or_conjugation(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, Chem.MolFromSmiles(smiles))


def test_no_numeric_change_and_prior_models_preserved(fields):
    assert (fields / "v7/opls/2024/opls-aa.prm").read_bytes() == (
        fields / "v8/opls/2024/opls-aa.prm"
    ).read_bytes()
    source = json.loads((fields / "v8/profile.json").read_text())["additional_source"]
    assert all(str(i) in source["atom_rows"] for i in range(251, 260))
    for smi in ("CC(=O)NC(C)=O", "Brc1ccccc1", "CCOC", "CCC#N"):
        mol = Chem.MolFromSmiles(smi)
        assert typed_atoms(assign(fields, mol, "v7")) == typed_atoms(
            assign(fields, mol)
        )
