"""Scoped source-charge reconstruction must not become a general gap fallback."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.emc_typing_audit import trace_typing
from island.forcefields.opls_environment_audit import tables
from island.forcefields.opls_tertiary_carbamate import PROFILE, parameters
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j154c")
    for name, profile in (("parent", "opls-source-domains-v1"), ("new", PROFILE)):
        install(profile, root / name)
    return root / "parent", root / "new"


def test_source_numeric_terms_preserved_and_reconstruction_declared(fields):
    parent, new = fields
    relative = "opls/2024/opls-aa."
    assert (parent / (relative + "define")).read_bytes() == (
        new / (relative + "define")
    ).read_bytes()
    before, after = [tables(p / (relative + "prm")) for p in fields]
    for key in ("BOND", "ANGLE", "TORSION", "TORSION_AUTO", "IMPROPER"):
        assert [r["text"] for r in before[key]] == [r["text"] for r in after[key]]
    for key, rows in before.items():
        assert [r["text"] for r in after[key]][: len(rows)] == [r["text"] for r in rows]
    manifest = json.loads((new / "profile.json").read_text())
    assert manifest["extension"]["model_status"].startswith(
        "research_source_class_reconstruction"
    )
    assert "NOT an explicit" in manifest["extension"]["derived_increment"]
    RecipeForceField("opls", profile=PROFILE)
    with pytest.raises(ValueError, match="already present"):
        parameters((new / (relative + "prm")).read_text())


@pytest.mark.parametrize(
    "smiles,charges",
    [
        ("COC(=O)N(C)C", [-0.11, -0.11]),
        ("COC(=O)N(C)CC", [-0.11, -0.05]),
        ("COC(=O)N(C)C(C)C", [-0.11, 0.01]),
    ],
)
def test_source_class_charges_and_native_permutation(fields, smiles, charges):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(mol, "opls", field_dir=fields[0])
    assigned = assign_polymer_parameters(mol, "opls", field_dir=fields[1])
    actual = typed_atoms(assigned)
    n = next(a for a in mol.GetAtoms() if a.GetSymbol() == "N")
    assert actual[n.GetIdx()] == ("n3tc", -0.14)
    assert sorted(
        actual[a.GetIdx()][1]
        for a in n.GetNeighbors()
        if a.GetHybridization() == Chem.HybridizationType.SP3
    ) == pytest.approx(charges)
    assert [q for t, q in actual.values() if t == "c3oe"] == [0.51]
    assert sum(q for _, q in actual.values()) == pytest.approx(0, abs=1e-8)
    order = list(reversed(range(mol.GetNumAtoms())))
    reverse = assign_polymer_parameters(
        Chem.RenumberAtoms(mol, order), "opls", field_dir=fields[1]
    )
    assert actual == {order[i]: value for i, value in typed_atoms(reverse).items()}


@pytest.mark.parametrize(
    "smiles",
    [
        "CNC(=O)O",
        "CN(C)C(=O)O",
        "CN1CCOCC1",
        "CN(C)COC",
        "COC(=O)N(C)c1ccccc1",
        "CN1CCOC1=O",
        "COC(=O)[N+](C)(C)C",
    ],
)
def test_other_chemistries_remain_outside_scope(fields, tmp_path, smiles):
    mol = Chem.MolFromSmiles(smiles)
    row = trace_typing(mol, "opls", tmp_path / "trace", field_dir=fields[1])
    assert not any(a["type"] == "n3tc" for a in row["atoms"])
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(mol, "opls", field_dir=fields[1])


@pytest.mark.parametrize(
    "smiles",
    ["CCOC(=O)N", "CCOC(=O)NC", "COC(=O)Nc1ccccc1", "CC(=O)N(C)C", "COC", "C1CCNCC1"],
)
def test_inherited_models_unchanged(fields, smiles):
    mol = Chem.MolFromSmiles(smiles)
    a, b = [assign_polymer_parameters(mol, "opls", field_dir=p) for p in fields]
    assert typed_atoms(a) == typed_atoms(b)
    assert a.parameters.replace(str(fields[0]), "FIELD") == b.parameters.replace(
        str(fields[1]), "FIELD"
    )
