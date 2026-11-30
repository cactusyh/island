"""Source charges, model identity, bounded transfer and native graph regression."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_junction_research import PROFILE, TRANSFERS
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j123")
    for profile in ("opls-polymer-v9", "opls-polymer-v10", PROFILE):
        install(profile, root / profile)
    return root


def assign(fields, smiles, profile="opls-polymer-v10"):
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else smiles
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / profile, backend_timeout=30
    )


@pytest.mark.parametrize(
    "smiles,charge",
    [("C1COCO1", 0.2), ("CC1OCCO1", 0.3), ("COC1CCCCO1", 0.3)],
)
def test_cyclic_acetal_source_charge_and_permutation(fields, smiles, charge):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    atoms = typed_atoms(assign(fields, mol))
    centers = [i for i, (kind, _) in atoms.items() if kind == "c4o2"]
    assert len(centers) == 1
    i = centers[0]
    assert atoms[i][1] == pytest.approx(charge)
    for neighbor in mol.GetAtomWithIdx(i).GetNeighbors():
        kind, q = atoms[neighbor.GetIdx()]
        if neighbor.GetAtomicNum() == 1:
            assert q == pytest.approx(0.1)
        elif neighbor.GetAtomicNum() == 8:
            assert (kind, q) == ("o2e", -0.4)
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-7)
    order = list(reversed(range(mol.GetNumAtoms())))
    shuffled = typed_atoms(assign(fields, Chem.RenumberAtoms(mol, order)))
    assert atoms == {order[i]: a for i, a in shuffled.items()}


def test_numeric_library_identical_and_rule_restriction(fields):
    paths = [
        fields / p / "opls/2024/opls-aa.prm"
        for p in ("opls-polymer-v9", "opls-polymer-v10")
    ]
    assert paths[0].read_bytes() == paths[1].read_bytes()
    rules = (fields / "opls-polymer-v10/opls/2024/opls-aa.top").read_text()
    for line in rules.splitlines():
        if line.split("\t")[0] in {"139", "250"}:
            assert "N(^6c)(C(~*)(~*)(~*))" in line
    # Source rows 243,987,988: keep the N-alkyl carbon out of amine types.
    atoms = typed_atoms(assign(fields, "CN(c1ccccc1)C(C)=O"))
    assert atoms[0] == ("c4", -0.11)
    assert atoms[1] == ("n3am0", -0.025)
    assert atoms[2] == ("c3a", -0.045)


@pytest.mark.parametrize(
    "smiles", ["CCOCC", "CC(=O)OC", "COc1ccccc1", "CN(C)c1ccccc1", "O=C1CCC(=O)N1"]
)
def test_controls_preserve_native_parameters(fields, smiles):
    assignments = [
        assign(fields, smiles, p)
        for p in ("opls-polymer-v9", "opls-polymer-v10", PROFILE)
    ]
    assert (
        typed_atoms(assignments[0])
        == typed_atoms(assignments[1])
        == typed_atoms(assignments[2])
    )
    prefixes = (
        "pair_",
        "special_bonds",
        "bond_coeff",
        "angle_coeff",
        "dihedral_coeff",
        "improper_coeff",
    )
    coeffs = [
        [s for s in a.parameters.splitlines() if s.startswith(prefixes)]
        for a in assignments
    ]
    assert coeffs[0] == coeffs[1] == coeffs[2]


@pytest.mark.parametrize("smiles", ["O=C(c1ccccc1)c1ccccc1", "O=C(Oc1ccccc1)c1ccccc1"])
def test_research_is_explicit_and_complete(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles)
    result = assign(fields, smiles, PROFILE)
    assert abs(sum(q for _, q in typed_atoms(result).values())) < 1e-7
    assert "dihedral_coeff" in result.parameters


@pytest.mark.parametrize(
    "smiles",
    [
        "CC1(C)OCCO1",
        "O=C1N(C)CCC1=O",
        "O=C1N(c2ccccc2)C(=O)c2ccccc21",
        "N#Cc1ccccc1",
        "COC(F)(F)F",
    ],
)
def test_unresolved_models_still_fail(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles, PROFILE)


def test_research_provenance_and_exactly_two_additions(fields):
    manifest = json.loads((fields / PROFILE / "profile.json").read_text())
    assert manifest["model_status"] == "experimental_analogy_not_standard_opls"
    research = manifest["additional_source"]["research_extension"]
    assert research["fitted"] is False
    assert research["physical_validation"] == "not_established"
    assert len(research["transfers"]) == 2
    original = (fields / "opls-polymer-v10/opls/2024/opls-aa.prm").read_text()
    new = (fields / PROFILE / "opls/2024/opls-aa.prm").read_text()
    additions = set(new.splitlines()) - set(original.splitlines())
    assert len(additions) == len(TRANSFERS)
    assert not (set(original.splitlines()) - set(new.splitlines()))
    for row in additions:
        assert "*" not in row and "?" not in row
    RecipeForceField("opls", profile=PROFILE)
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile=PROFILE)
    with pytest.raises(ValueError, match="v6-v8"):
        RecipeForceField("opls", profile=PROFILE, backend="fragments")


def test_qm_protocols_are_not_pooled_or_silently_accepted(tmp_path):
    from scripts.compare_j117_qm import scan_identity
    from scripts.qm_torsion_scan import worker

    request = {
        "id": "scan",
        "smiles": "CCCC",
        "torsion": [0, 1, 2, 3],
        "method": "b3lyp-d3bj/def2-svp",
    }
    assert scan_identity(request) != scan_identity(
        {**request, "calculation": "rigid_single_point"}
    )
    assert scan_identity(request) != scan_identity({**request, "method": "hf/sto-3g"})
    assert scan_identity(request) == scan_identity({**request, "angle_deg": 90})
    with pytest.raises(ValueError, match="protocol"):
        worker({**request, "calculation": "unknown"}, tmp_path / "invalid")
    assert not (tmp_path / "invalid").exists()


def test_panel_comparison_rejects_changed_caps():
    from scripts.validate_j123_controls import compare

    key = ("fixed982", "PI1")
    record = {
        "id": "PI1",
        "panel": "fixed982",
        "psmiles": "*CC*",
        "dp": 4,
        "end_groups": [None, None],
        "assigned": False,
    }
    assert compare({key: record}, {key: {**record, "assigned": True}}) == [key]
    with pytest.raises(ValueError, match="Chemical input changed"):
        compare({key: record}, {key: {**record, "end_groups": ["*C", "*C"]}})


def test_prepared_qm_geometry_binding_and_restraint_roundoff(tmp_path):
    from hashlib import sha256

    from rdkit.Chem import AllChem

    from scripts.compare_j117_qm import restraint_phase
    from scripts.qm_torsion_scan import load_prepared_geometry

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(mol, randomSeed=173) == 0
    path = tmp_path / "geometry.mol"
    Chem.MolToMolFile(mol, str(path))
    reference = {"path": str(path), "sha256": sha256(path.read_bytes()).hexdigest()}
    assert load_prepared_geometry(mol, reference).GetNumAtoms() == mol.GetNumAtoms()
    with pytest.raises(ValueError, match="hash"):
        load_prepared_geometry(mol, {**reference, "sha256": "wrong"})
    other = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    with pytest.raises(ValueError, match="atom order"):
        load_prepared_geometry(other, reference)
    assert restraint_phase({0: 20000.0, 180: -4.45e-12}) == 180
    with pytest.raises(ValueError, match="Unqualified"):
        restraint_phase({0: 20000.0, 180: -0.01})
    with pytest.raises(ValueError, match="Invalid"):
        restraint_phase({0: float("nan"), 180: 0.0})


def test_incomplete_preparation_cannot_be_a_complete_qm_scan(tmp_path):
    from scripts.prepare_j123_qm import write_preparation

    rows = [
        {"status": "converged", "prepared_request": {"id": "first"}},
        {"status": "failed", "point": 1},
    ]
    with pytest.raises(SystemExit, match="no runnable manifest"):
        write_preparation(tmp_path, rows)
    assert json.loads((tmp_path / "preparation.json").read_text()) == rows
    assert not (tmp_path / "manifest.json").exists()
