"""Nitrile source charges/LJ, complete-graph transfer and scope boundaries."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_polymer_v5 import source_evidence
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j114-fields")
    for version in ("v4", "v5"):
        install("opls-polymer-" + version, root / version)
    return root


def assign(fields, smiles, version="v5"):
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else smiles
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / version, backend_timeout=15
    )


@pytest.mark.parametrize(
    "smiles,source_alpha_row",
    [("CC#N", "755"), ("CCC#N", "756"), ("CC(C)C#N", "757"), ("CC(C)(C)C#N", "758")],
)
def test_nitrile_charges_and_lj_against_raw_source(fields, smiles, source_alpha_row):
    # The oracle is the independently pinned raw BOSS rows, not .define's
    # acetonitrile residue or the new increment expressions.
    manifest = json.loads((fields / "v5/profile.json").read_text())
    rows = manifest["additional_source"]["atom_rows"]
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    result = assign(fields, mol)
    actual = typed_atoms(result)
    alpha, cyano, nitrogen = mol.GetSubstructMatch(Chem.MolFromSmarts("[C]-[C]#[N]"))
    expected = {alpha: source_alpha_row, cyano: "754", nitrogen: "753"}
    expected.update(
        (a.GetIdx(), "759")
        for a in mol.GetAtomWithIdx(alpha).GetNeighbors()
        if a.GetAtomicNum() == 1
    )
    for index, source_row in expected.items():
        charge, sigma, epsilon = map(float, rows[source_row].split()[3:6])
        kind, assigned_charge = actual[index]
        assert assigned_charge == pytest.approx(charge, abs=1e-7)
        pair = next(
            line.split()
            for line in result.parameters.splitlines()
            if line.startswith("pair_coeff") and f"# {kind},{kind}" in line
        )
        assert list(map(float, pair[3:5])) == pytest.approx([epsilon, sigma])
    assert sum(q for _, q in actual.values()) == pytest.approx(0, abs=1e-7)


@pytest.mark.parametrize(
    "smiles",
    [
        "CCC#N",
        "CC(C)C#N",
        "CC(C)(C)C#N",
        "CCCC#N",
        "CCC(C#N)CC(C#N)CCC#N",
    ],
)
def test_complete_graph_gain_and_atom_order_invariance(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles, "v4")
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    original = typed_atoms(assign(fields, mol))
    order = list(reversed(range(mol.GetNumAtoms())))
    reordered = typed_atoms(assign(fields, Chem.RenumberAtoms(mol, order)))
    assert original == {order[i]: value for i, value in reordered.items()}
    assert sum(q for _, q in original.values()) == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize(
    "smiles",
    [
        "N#Cc1ccccc1",  # no verified CA-CA-CZ-NZ torsion
        "N#CCC#N",  # adjacent alpha-carbon angle remains missing
        "N#CC(C#N)",  # geminal dinitrile
        "OC(C)C#N",  # alpha heteroatom requires a different charge model
        "C=CC#N",  # conjugated nitrile
        "N#CCc1ccccc1",  # benzyl nitrile has a distinct source model
    ],
)
def test_unsupported_contexts_are_not_silently_completed(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles)


@pytest.mark.parametrize(
    "smiles",
    [
        "CC(=O)N(C)c1ccccc1",
        "CC(=O)NCC",
        "CCOC(=O)C",
        "CC1CCOCC1",
        "O=[N+]([O-])c1ccccc1",
        "CC(C)[N+](=O)[O-]",
        "Cc1ccccc1S(=O)(=O)c1ccccc1C",
        "CC=C(C)CC",
        "CCCl",
    ],
)
def test_existing_chemistries_keep_exported_charges_and_coefficients(fields, smiles):
    old, new = (assign(fields, smiles, version) for version in ("v4", "v5"))
    assert typed_atoms(old) == typed_atoms(new)
    # The exported field-location metadata necessarily differs by profile.
    assert old.parameters.replace(
        str(fields / "v4"), "<FIELD>"
    ) == new.parameters.replace(str(fields / "v5"), "<FIELD>")


def test_profile_provenance_and_unchanged_bonded_terms(fields, tmp_path):
    with pytest.raises(FileNotFoundError):
        source_evidence(tmp_path)
    raw = tmp_path / "opls/2024/src/oplsaa.par"
    raw.parent.mkdir(parents=True)
    raw.write_text("unvalidated parameter source\n")
    with pytest.raises(ValueError, match="raw source differs"):
        source_evidence(tmp_path)
    manifest = json.loads((fields / "v5/profile.json").read_text())
    assert manifest["numerical_parameters_changed"] is True
    assert manifest["additional_source"]["bonded_terms_changed"] is False
    old, new = [
        (fields / v / "opls/2024/opls-aa.prm").read_text() for v in ("v4", "v5")
    ]
    for name in (
        "DEFINE",
        "BOND",
        "ANGLE",
        "ANGLE_AUTO",
        "TORSION",
        "TORSION_AUTO",
        "IMPROPER",
    ):
        assert (
            old.split(f"ITEM\t{name}\n")[1].split("ITEM\tEND")[0]
            == new.split(f"ITEM\t{name}\n")[1].split("ITEM\tEND")[0]
        )
    RecipeForceField("opls", profile="opls-polymer-v5")
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile="opls-polymer-v5")
