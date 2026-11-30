"""Conditional-fit reproducibility, data boundaries and unchanged historical models."""

import copy
import json
import tarfile
from hashlib import sha256
from pathlib import Path

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.opls_nitrile_fit import (
    K_KCAL_MOL_RAD2,
    PROFILE,
    REFERENCE_COMPARISON_SHA256,
)
from island.workflows.recipe_config import RecipeForceField
from scripts.check_j125_prediction import check
from scripts.check_opls_polymer_profile import typed_atoms
from scripts.fit_j125_nitrile import samples, solve


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    out = tmp_path_factory.mktemp("j125-qm")
    evidence = Path("docs/evidence/phase_4j124")
    with tarfile.open(evidence / "qm.tar.gz") as archive:
        for i in range(14):
            folder = out / f"point-{i:03d}"
            folder.mkdir()
            for name in ("result.json", "optimized.mol"):
                (folder / name).write_bytes(
                    archive.extractfile(f"point-{i:03d}/{name}").read()
                )
    raw = (evidence / "qm-comparison.json").read_bytes()
    assert sha256(raw).hexdigest() == REFERENCE_COMPARISON_SHA256
    return json.loads(raw), out


def test_reproduce_fit_from_actual_bound_QM_angles(reference):
    comparison, root = reference
    data = samples(comparison, root)
    result = solve(data)
    assert result["installed_K_kcal_mol_rad2"] == K_KCAL_MOL_RAD2
    assert result["scores"]["training"]["points"] == 4
    assert result["scores"]["holdout"]["points"] == 8
    assert result["physical_validation"] == "not_established"
    assert any(abs(r["actual_bend_deg"] - r["bend_deg"]) > 1e-4 for r in data)
    changed = copy.deepcopy(data)
    for row in changed:
        if row["role"] == "holdout":
            row["QM_increment_kcal_mol"] += 10
    # Holdout energies must not influence the coefficient.
    assert solve(changed)["installed_K_kcal_mol_rad2"] == K_KCAL_MOL_RAD2
    assert solve(changed)["scores"]["holdout"]["RMSE_kcal_mol"] > 9


@pytest.mark.parametrize(
    "case", ["missing", "duplicate", "method", "energy", "hash", "profile"]
)
def test_reject_unbound_or_incomplete_reference(reference, case):
    comparison, root = reference
    value = copy.deepcopy(comparison)
    if case == "missing":
        value["points"].pop()
    elif case == "duplicate":
        value["points"][1] = copy.deepcopy(value["points"][2])
    elif case == "method":
        value["points"][1]["request"]["method"] = "hf/sto-3g"
    elif case == "energy":
        value["points"][1]["qm_energy_hartree"] += 1
    elif case == "hash":
        value["points"][1]["qm_result_sha256"] = "0" * 64
    else:
        value["profile"]["installed"]["opls/2024/opls-aa.prm"] = "0" * 64
    with pytest.raises(ValueError):
        samples(value, root)


def test_reject_changed_geometry(reference, tmp_path):
    comparison, root = reference
    for name in ("result.json", "optimized.mol"):
        folder = tmp_path / "point-000"
        folder.mkdir(exist_ok=True)
        (folder / name).write_bytes((root / "point-000" / name).read_bytes())
    (folder / "optimized.mol").write_text("changed")
    with pytest.raises(ValueError, match="Changed QM geometry"):
        samples(comparison, tmp_path)


def test_nonpositive_fit_is_not_installed(reference):
    data = samples(*reference)
    for row in data:
        if row["role"] == "training":
            row["QM_increment_kcal_mol"] = row["fixed_MM_increment_kcal_mol"] - 1
    with pytest.raises(ValueError, match="Nonpositive"):
        solve(data)


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    out = tmp_path_factory.mktemp("j125-fields")
    for p in ("opls-junction-research-v2", PROFILE):
        install(p, out / p)
    return out


def assign(fields, smiles, profile):
    return assign_polymer_parameters(
        Chem.MolFromSmiles(smiles),
        "opls",
        field_dir=fields / profile,
        backend_timeout=30,
    )


def test_one_angle_only_and_historical_parameters_and_sources_unchanged(fields):
    old = fields / "opls-junction-research-v2"
    new = fields / PROFILE
    historical = json.loads(Path("docs/evidence/phase_4j124/profile.json").read_text())
    current = json.loads((old / "profile.json").read_text())
    # Archived native run predates J124's limitation-text correction.
    for key in ("installed", "base", "additional_source", "model_status"):
        assert current[key] == historical[key]
    name = "opls/2024/opls-aa.prm"
    a, b = (old / name).read_text(), (new / name).read_text()
    assert b == a.replace(
        "c3a\tc2n\tn1\t150\t180\n", f"c3a\tc2n\tn1\t{K_KCAL_MOL_RAD2}\t180\n"
    )
    assert (old / "opls/2024/opls-aa.top").read_bytes() == (
        new / "opls/2024/opls-aa.top"
    ).read_bytes()
    metadata = json.loads((new / "profile.json").read_text())
    assert metadata["model_status"] == "experimental_qm_fit_not_standard_opls"
    fit = metadata["additional_source"]["research_extension"]
    assert fit["fitted"] is True
    assert fit["physical_validation"] == "not_established"
    assert fit["bend_fit"]["reference_comparison_sha256"] == REFERENCE_COMPARISON_SHA256
    RecipeForceField("opls", profile=PROFILE)
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile=PROFILE)
    with pytest.raises(ValueError, match="v6-v8"):
        RecipeForceField("opls", profile=PROFILE, backend="fragments")


@pytest.mark.parametrize(
    "smiles",
    ["CCC#N", "CCOCC", "O=C(c1ccccc1)c1ccccc1", "N#Cc1ccccc1", "N#Cc1ccc(C#N)cc1"],
)
def test_native_charge_topology_and_all_other_coefficients_unchanged(fields, smiles):
    a, b = [assign(fields, smiles, p) for p in ("opls-junction-research-v2", PROFILE)]
    assert typed_atoms(a) == typed_atoms(b)
    assert a.data == b.data

    def coefficients(assignment):
        return [
            r
            for r in assignment.parameters.splitlines()
            if r.startswith(
                (
                    "pair_",
                    "special_bonds",
                    "bond_coeff",
                    "angle_coeff",
                    "dihedral_coeff",
                    "improper_coeff",
                )
            )
        ]

    old, new = coefficients(a), coefficients(b)
    assert len(old) == len(new)
    changed = 0
    for x, y in zip(old, new, strict=True):
        if x != y:
            assert x.startswith("angle_coeff")
            assert "# c3a,c2n,n1" in x.replace("c2na", "c2n")
            assert list(map(float, x.split()[2:4])) == [150.0, 180.0]
            assert list(map(float, y.split()[2:4])) == [K_KCAL_MOL_RAD2, 180.0]
            changed += 1
    assert changed == (1 if "c1" in smiles and "N#C" in smiles else 0)


@pytest.mark.parametrize(
    "smiles",
    ["N#Cc1ccncc1", "COC(C#N)c1ccccc1", "O=C1N(c2ccccc2)C(=O)c2ccccc21", "COC(F)(F)F"],
)
def test_unsupported_models_remain_errors(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles, PROFILE)


def test_prediction_check_rejects_missing_and_wrong_native_energies(reference):
    comparison, root = reference
    fitted = solve(samples(comparison, root))
    fitted["reference_comparison_sha256"] = REFERENCE_COMPARISON_SHA256
    # v2 energies must not pass as the installed fitted model, even if relabelled.
    value = copy.deepcopy(comparison)
    value["profile"]["profile"] = PROFILE
    with pytest.raises(ValueError, match="Native energy"):
        check(fitted, value)
    value["points"].pop()
    with pytest.raises(ValueError, match="Incomplete"):
        check(fitted, value)


def prospective_data():
    from scripts.fit_j125_nitrile import GRID

    requests = [
        {"id": name, "bend_deg": bend, "azimuth_deg": azimuth}
        for name in ("para_methylbenzonitrile", "ortho_chlorobenzonitrile")
        for bend, azimuth in sorted(GRID)
    ]
    raw = json.dumps(requests).encode()
    profile = {"profile": PROFILE}
    protocol = {
        "manifest_sha256": sha256(raw).hexdigest(),
        "frozen_K_kcal_mol_rad2": K_KCAL_MOL_RAD2,
        "profile": profile,
        "criteria_per_molecule_excluding_zero": {
            "RMSE_kcal_mol_max": 0.5,
            "max_abs_error_kcal_mol_max": 1,
        },
        "interpretation": "synthetic harness input",
    }
    comparison = {
        "profile": profile,
        "points": [
            {
                "request": r,
                "status": "compared",
                "qm_energy_hartree": 0,
                "mm_energy_kcal_mol": 0,
            }
            for r in requests
        ],
    }
    return comparison, protocol, raw


def test_prospective_thresholds_exclude_zero_and_reject_bad_model():
    from scripts.assess_j125_holdouts import assess

    comparison, protocol, raw = prospective_data()
    result = assess(comparison, protocol, raw)
    assert result["passed"] and all(r["points"] == 6 for r in result["groups"])
    comparison["points"][1]["mm_energy_kcal_mol"] = 2
    assert not assess(comparison, protocol, raw)["passed"]
    comparison["points"][1]["status"] = "qm_not_converged"
    assert not assess(comparison, protocol, raw)["passed"]


def test_prospective_manifest_and_model_binding():
    from scripts.assess_j125_holdouts import assess

    comparison, protocol, raw = prospective_data()
    with pytest.raises(ValueError, match="reference or frozen model"):
        assess(comparison, protocol, raw + b" ")
    comparison["profile"] = {"profile": "opls-junction-research-v2"}
    with pytest.raises(ValueError, match="reference or frozen model"):
        assess(comparison, protocol, raw)
