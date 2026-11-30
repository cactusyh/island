"""Source identity, exact terminal proper, unchanged models and strict boundaries."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_nitrile_junction import PROFILE
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j124")
    for profile in ("opls-junction-research-v1", PROFILE):
        install(profile, root / profile)
    return root


def assign(fields, mol, profile=PROFILE):
    if isinstance(mol, str):
        mol = Chem.MolFromSmiles(mol)
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / profile, backend_timeout=30
    )


def test_source_charges_LJ_zero_proper_and_topology(fields):
    mol = Chem.AddHs(Chem.MolFromSmiles("N#Cc1ccccc1"))
    a = assign(fields, mol)
    atoms = typed_atoms(a)
    rows = json.loads((fields / PROFILE / "profile.json").read_text())[
        "additional_source"
    ]["atom_rows"]
    for site, source in [(0, 262), (1, 261), (2, 260)]:
        q, sigma, eps = map(float, rows[str(source)].split()[3:6])
        kind, actual = atoms[site]
        assert actual == pytest.approx(q, abs=1e-7)
        line = next(
            l
            for l in a.parameters.splitlines()
            if l.startswith("pair_coeff") and f"# {kind},{kind}" in l
        )
        assert list(map(float, line.split()[3:5])) == pytest.approx([eps, sigma])
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-7)
    assert len(a.site_groups) == mol.GetNumAtoms()
    from island.forcefields.emc_graph import _section

    assert len(_section(a.data, "Bonds").splitlines()) == mol.GetNumBonds()
    terminal = [
        l
        for l in a.parameters.splitlines()
        if l.startswith("dihedral_coeff") and "n1" in l
    ]
    assert len(terminal) == 1
    assert list(map(float, terminal[0].split()[2:7])) == [0] * 5
    order = list(reversed(range(mol.GetNumAtoms())))
    assert atoms == {
        order[i]: v
        for i, v in typed_atoms(assign(fields, Chem.RenumberAtoms(mol, order))).items()
    }
    with pytest.raises(ForceFieldError):
        assign(fields, mol, "opls-junction-research-v1")


@pytest.mark.parametrize(
    "smiles",
    ["N#Cc1ccc(C#N)cc1", "COc1ccc(C#N)cc1", "N#Cc1ccc(Cl)cc1", "CCc1ccc(C#N)cc1"],
)
def test_existing_nitrile_substitution_models_get_complete_terms(fields, smiles):
    assert assign(fields, smiles).parameters


@pytest.mark.parametrize(
    "smiles", ["CCC#N", "CCOCC", "O=C(c1ccccc1)c1ccccc1", "O=C(Oc1ccccc1)c1ccccc1"]
)
def test_previously_complete_models_keep_all_coefficients(fields, smiles):
    a, b = [assign(fields, smiles, p) for p in ("opls-junction-research-v1", PROFILE)]
    assert typed_atoms(a) == typed_atoms(b)
    prefixes = (
        "pair_",
        "special_bonds",
        "bond_coeff",
        "angle_coeff",
        "dihedral_coeff",
        "improper_coeff",
    )
    assert [l for l in a.parameters.splitlines() if l.startswith(prefixes)] == [
        l for l in b.parameters.splitlines() if l.startswith(prefixes)
    ]


@pytest.mark.parametrize(
    "smiles",
    ["N#Cc1ccncc1", "COC(C#N)c1ccccc1", "O=C1N(c2ccccc2)C(=O)c2ccccc21", "COC(F)(F)F"],
)
def test_unresolved_domains_are_not_filled(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles)


def test_explicit_profile_and_only_one_added_row(fields):
    old = (fields / "opls-junction-research-v1/opls/2024/opls-aa.prm").read_text()
    new = (fields / PROFILE / "opls/2024/opls-aa.prm").read_text()
    assert set(new.splitlines()) - set(old.splitlines()) == {
        "c3a\tc3a\tc2n\tn1\t0\t1\t0"
    }
    assert not (set(old.splitlines()) - set(new.splitlines()))
    assert (fields / PROFILE / "opls/2024/opls-aa.top").read_bytes() == (
        fields / "opls-junction-research-v1/opls/2024/opls-aa.top"
    ).read_bytes()
    m = json.loads((fields / PROFILE / "profile.json").read_text())
    n = m["additional_source"]["research_extension"]["terminal_nitrile"]
    assert n["exact_aromatic_source_row"] is False
    assert m["model_status"] == "experimental_analogy_not_standard_opls"
    RecipeForceField("opls", profile=PROFILE)
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile=PROFILE)
    with pytest.raises(ValueError, match="v6-v8"):
        RecipeForceField("opls", profile=PROFILE, backend="fragments")
