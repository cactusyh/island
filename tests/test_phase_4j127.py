"""Force-field isolation and native export of the scoped imide calibration."""

import json

import pytest
from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_imide_fit import PARENT, PROFILE
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def installed(tmp_path_factory):
    root = tmp_path_factory.mktemp("imide-calibration")
    for name in (PARENT, PROFILE):
        install(name, root / name)
    return root


@pytest.mark.parametrize(
    ("smiles", "pair", "expected"),
    [
        ("CC(=O)N(C)C(C)=O", "cidm,nidm", 1.38342),
        ("O=C1N(c2ccccc2)C(=O)c2ccccc21", "cipa,nipa", 1.38964),
        ("CCN1C(=O)CCC1=O", "cism,nism", 1.335),
        ("CN1C(=O)c2ccccc2C1=O", "cipm,nipm", 1.335),
    ],
)
def test_scoped_native_bonds_and_parent_charges(installed, smiles, pair, expected):
    mol = Chem.MolFromSmiles(smiles)
    old, new = [
        assign_polymer_parameters(mol, "opls", field_dir=installed / name)
        for name in (PARENT, PROFILE)
    ]
    assert typed_atoms(old) == typed_atoms(new)
    for obj, length in [(old, 1.335), (new, expected)]:
        values = [
            line.partition("#")[0].split()
            for line in obj.parameters.splitlines()
            if line.startswith("bond_coeff") and line.partition("#")[2].strip() == pair
        ]
        assert len(values) == 1 and float(values[0][-1]) == length
        assert "3 impropers" in obj.data
    manifest = json.loads((installed / PROFILE / "profile.json").read_text())
    assert manifest["parent_installed"] == old.field_sha256
    assert manifest["installed"] == new.field_sha256
    RecipeForceField("opls", profile=PROFILE)


def test_distinct_starting_conformers_do_not_pool_energy_zeros():
    from scripts.compare_j117_qm import scan_identity

    request = {
        "name": "scan",
        "smiles": "CCCC",
        "torsion": [0, 1, 2, 3],
        "method": "b3lyp-d3bj/def2-svp",
    }
    assert scan_identity(request) == scan_identity(dict(request, initial_seed=2026))
    assert scan_identity(request) != scan_identity(dict(request, initial_seed=173))
    assert scan_identity(request) != scan_identity(
        dict(request, initial_geometry={"path": "start.mol"})
    )
