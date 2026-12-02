import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_silyl_ether import with_parameters
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    path = tmp_path_factory.mktemp("silyl") / "field"
    install("opls-silyl-ether-research-v1", path)
    return path


@pytest.mark.parametrize(
    "smiles",
    ["CO[Si](C)(C)C", "CCO[Si](C)(C)C", "CCCO[Si](C)(C)C", "CC(C)O[Si](C)(C)C"],
)
def test_complete_neutral_scoped_model(field, smiles):
    a = assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)
    atoms = list(typed_atoms(a).values())
    assert sum(q for _, q in atoms) == pytest.approx(0, abs=1e-8)
    assert sum(t == "o2tms" for t, _ in atoms) == 1


@pytest.mark.parametrize(
    "smiles",
    [
        "CO[Si](C)(C)O[Si](C)(C)C",
        "C=C[Si](C)(C)O[Si](C)(C)C",
        "CO[Si](C)(C)CC",
        "CC(C)(C)O[Si](C)(C)C",
        "FC(F)O[Si](C)(C)C",
    ],
)
def test_unvalidated_silicon_junctions_remain_rejected(field, smiles):
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)


def test_nonfinite_diagnostic_coefficients_rejected():
    with pytest.raises(ValueError, match="Finite"):
        with_parameters("", float("nan"), [0] * 5)


def test_training_grid_cannot_drop_holdouts_or_change_quantum_method():
    from copy import deepcopy

    from scripts.calibrate_j150_silyl_ether import MODELS, validate_scan_identity

    jobs = []
    for name, (smi, smarts, train) in MODELS.items():
        path = Chem.AddHs(Chem.MolFromSmiles(smi)).GetSubstructMatch(
            Chem.MolFromSmarts(smarts)
        )
        jobs.extend(
            {
                "name": name,
                "smiles": smi,
                "torsion": path,
                "angle_deg": angle,
                "method": "b3lyp-d3bj/def2-svp",
                "calculation": "prepared_single_point",
            }
            for angle in range(-150, 181, 30 if train else 60)
        )
    validate_scan_identity(jobs)
    with pytest.raises(ValueError, match="Complete"):
        validate_scan_identity(jobs[:-1])
    with pytest.raises(ValueError, match="duplicate"):
        validate_scan_identity(jobs + [jobs[0]])
    changed = deepcopy(jobs)
    changed[0]["method"] = "hf/sto-3g"
    with pytest.raises(ValueError, match="protocol"):
        validate_scan_identity(changed)
