"""Pyridine position-specific source values, completeness and strict boundaries."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    out = tmp_path_factory.mktemp("j122")
    for version in ("v8", "v9"):
        install("opls-polymer-" + version, out / version)
    return out


def assign(fields, mol, version="v9"):
    if isinstance(mol, str):
        mol = Chem.MolFromSmiles(mol)
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / version, backend_timeout=15
    )


def test_independent_ring_distance_source_charges_and_LJ(fields):
    mol = Chem.AddHs(Chem.MolFromSmiles("n1ccccc1"))
    result = assign(fields, mol)
    atoms = typed_atoms(result)
    rows = json.loads((fields / "v9/profile.json").read_text())["additional_source"][
        "atom_rows"
    ]
    nitrogen = next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 7:
            ref = 520
        else:
            center = atom if atom.GetAtomicNum() == 6 else atom.GetNeighbors()[0]
            distance = len(Chem.GetShortestPath(mol, nitrogen, center.GetIdx())) - 1
            ref = (520 if atom.GetAtomicNum() == 6 else 523) + distance
        charge, sigma, epsilon = map(float, rows[str(ref)].split()[3:6])
        kind, actual = atoms[atom.GetIdx()]
        assert actual == pytest.approx(charge, abs=1e-7)
        coeff = next(
            line.split()
            for line in result.parameters.splitlines()
            if line.startswith("pair_coeff") and f"# {kind},{kind}" in line
        )
        assert list(map(float, coeff[3:5])) == pytest.approx([epsilon, sigma])
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-7)
    for order in [
        list(reversed(range(mol.GetNumAtoms()))),
        list(range(3, mol.GetNumAtoms())) + [0, 1, 2],
    ]:
        other = typed_atoms(assign(fields, Chem.RenumberAtoms(mol, order)))
        assert atoms == {order[i]: v for i, v in other.items()}
    with pytest.raises(ForceFieldError):
        assign(fields, mol, "v8")


@pytest.mark.parametrize(
    "smiles",
    [
        "Cc1ccccn1",
        "CCc1ccccn1",
        "Cc1ccncc1",
        "c1ccc(-c2ccccn2)cc1",
        "Fc1ccccn1",
        "Oc1ccccn1",
        "c1ccc2ncccc2c1",
        "c1cnccn1",
        "[nH+]1ccccc1",
        "[O-][n+]1ccccc1",
        "CC(c1ccccn1)CC",
    ],
)
def test_unqualified_substitution_fusion_and_ions_stay_unsupported(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles)


@pytest.mark.parametrize(
    "smiles",
    ["COc1ccccc1", "Brc1ccccc1", "Fc1ccccc1", "O=C1CCC(=O)N1", "CCC#N", "CCOCC"],
)
def test_existing_models_keep_all_numerical_coefficients(fields, smiles):
    a, b = [assign(fields, smiles, v) for v in ("v8", "v9")]
    assert typed_atoms(a) == typed_atoms(b)
    for prefix in (
        "pair_coeff",
        "bond_coeff",
        "angle_coeff",
        "dihedral_coeff",
        "improper_coeff",
        "pair_modify",
        "special_bonds",
    ):
        assert [s for s in a.parameters.splitlines() if s.startswith(prefix)] == [
            s for s in b.parameters.splitlines() if s.startswith(prefix)
        ]


def test_recipe_model_is_explicit_and_fragment_domain_unchanged():
    RecipeForceField("opls", profile="opls-polymer-v9")
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile="opls-polymer-v9")
    with pytest.raises(ValueError, match="v6-v8"):
        RecipeForceField("opls", profile="opls-polymer-v9", backend="fragments")
