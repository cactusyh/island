"""Independent source charges, scoped coverage and unsupported-context checks."""

import subprocess
import sys
from pathlib import Path

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_graph import _field_elements
from island.forcefields.emc_profiles import install
from island.forcefields.opls_polymer_v4 import source_evidence
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import SOURCE_MODELS, source_atoms, typed_atoms
from scripts.validate_j107b_coverage import SOURCE_MODELS as V2_MODELS


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j113-fields")
    for label, profile in [("old", "opls-polymer-v3"), ("new", "opls-polymer-v4")]:
        install(profile, root / label)
    return root


def assign(fields, smiles, version="new"):
    return assign_polymer_parameters(
        Chem.MolFromSmiles(smiles),
        "opls",
        field_dir=fields / version,
        backend_timeout=15,
    )


@pytest.mark.parametrize(
    "residue,smiles",
    SOURCE_MODELS
    + V2_MODELS
    + [
        ("MECA", "CCOC(=O)NC"),
        ("PMCA", "COC(=O)Nc1ccccc1"),
        ("MEAL", "CNc1ccccc1"),
        ("DMAL", "CN(C)c1ccccc1"),
        ("BNAM", "NCc1ccccc1"),
        ("DMES", "CSC"),
        ("EMES", "CCSC"),
        ("MESH", "CS"),
        ("MSME", "CS(=O)(=O)C"),
        ("ACAN", "CC(=O)Nc1ccccc1"),
        ("BZAM", "NC(=O)c1ccccc1"),
        ("THAN", "CSc1ccccc1"),
        ("DPHS", "O=S(=O)(c1ccccc1)c1ccccc1"),
    ],
)
def test_native_residue_types_and_charges(fields, residue, smiles):
    field = fields / "new"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    expected = source_atoms(
        (field / "opls/2024/opls-aa.define").read_text(),
        residue,
        mol,
        _field_elements(field, "opls/2024/opls-aa"),
    )
    actual = typed_atoms(assign(fields, smiles))
    assert actual.keys() == expected.keys()
    for atom, (kind, charge) in expected.items():
        assert actual[atom][0] == kind
        assert actual[atom][1] == pytest.approx(charge, abs=1e-6)


@pytest.mark.parametrize(
    "smiles,alpha_charge",
    [
        ("C[N+](=O)[O-]", 0.02),
        ("CC[N+](=O)[O-]", 0.08),
        ("CC(C)[N+](=O)[O-]", 0.14),
        ("CC(C)(C)[N+](=O)[O-]", 0.20),
    ],
)
def test_nitro_source_rows_760_to_766(fields, smiles, alpha_charge):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    result = assign(fields, smiles)
    atoms = typed_atoms(result)
    nitrogen = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
    alpha = next(a for a in nitrogen.GetNeighbors() if a.GetAtomicNum() == 6)
    assert atoms[nitrogen.GetIdx()] == ("n3o2", pytest.approx(0.54))
    assert atoms[alpha.GetIdx()] == ("c4", pytest.approx(alpha_charge))
    for atom in nitrogen.GetNeighbors():
        if atom.GetAtomicNum() == 8:
            assert atoms[atom.GetIdx()] == ("o1n1", pytest.approx(-0.37))
    for atom in alpha.GetNeighbors():
        if atom.GetAtomicNum() == 1:
            assert atoms[atom.GetIdx()] == ("h1no", pytest.approx(0.06))
    if alpha.GetTotalNumHs(includeNeighbors=True):
        line = next(
            l
            for l in result.parameters.splitlines()
            if l.startswith("pair_coeff") and "# h1no,h1no" in l
        )
        assert list(map(float, line.split()[3:5])) == [0.015, 2.5]
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-6)


def test_nitrobenzene_source_rows_767_768(fields):
    result = assign(fields, "O=[N+]([O-])c1ccccc1")
    atoms = typed_atoms(result)
    assert atoms[1] == ("n3o2", pytest.approx(0.65))
    assert atoms[3] == ("c3a", pytest.approx(0.09))
    assert atoms[0] == atoms[2] == ("o1n1", pytest.approx(-0.37))
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-6)


def test_n_aryl_tertiary_amide_source_rows_987_988(fields):
    atoms = typed_atoms(assign(fields, "CC(=O)N(C)c1ccccc1"))
    assert atoms[3] == ("n3am0", pytest.approx(-0.025))
    assert atoms[5] == ("c3a", pytest.approx(-0.045))
    assert atoms[4] == ("c4", pytest.approx(-0.11))
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize(
    "smiles",
    [
        "C[N+](=O)[O-]",
        "O=[N+]([O-])c1ccccc1",
        "CC(=O)N(C)c1ccccc1",
        "CC1CCOCC1",
        "CC=C(C)CC",
        "Cc1ccccc1S(=O)(=O)c1ccccc1C",
    ],
)
def test_new_coverage_against_same_environment_old_profile(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles, "old")
    assign(fields, smiles)


@pytest.mark.parametrize(
    "smiles",
    [
        "CC(=O)N(C)C(C)=O",  # second acyl is not an alkyl substituent
        "CN1C(=O)c2ccccc2C1=O",  # tertiary aromatic imide
        "CO[N+](=O)[O-]",  # nitrate ester is not nitroalkane
        "COP(=O)(O)O",
        "CS(=O)C",
        "CCC#N",
        "CNC(=O)c1ccccc1",  # missing CA-C-N-CT torsion remains an error
        "CCC(C)[N+](=O)[O-]",  # missing CT-CT-CT-NO torsion
        "CCC(C)=CCCO",  # an alkene/terminal-alcohol junction remains missing
    ],
)
def test_unsupported_contexts_remain_errors(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles)


def test_missing_raw_source_rejected_and_bonded_sections_unchanged(fields, tmp_path):
    with pytest.raises(FileNotFoundError):
        source_evidence(tmp_path)
    raw = tmp_path / "opls/2024/src/oplsaa.par"
    raw.parent.mkdir(parents=True)
    raw.write_text("unvalidated parameter source\n")
    with pytest.raises(ValueError, match="raw source differs"):
        source_evidence(tmp_path)
    old, new = [
        (fields / label / "opls/2024/opls-aa.prm").read_text()
        for label in ("old", "new")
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
            == (new.split(f"ITEM\t{name}\n")[1].split("ITEM\tEND")[0])
        )
    RecipeForceField("opls", profile="opls-polymer-v4")
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile="opls-polymer-v4")


def test_benchmark_cli_help_after_stage_merge():
    script = Path(__file__).resolve().parents[1] / "scripts/benchmark_final_graphs.py"
    result = subprocess.run(
        [sys.executable, str(script), "--help"],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "--fields" in result.stdout
