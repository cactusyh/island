"""Statistical and provenance gates must not turn incomplete MD into validation."""

import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from island.analysis.equilibration import EquilibrationPolicy, series
from island.analysis.property_campaign import (
    aggregate,
    analyze,
    analyze_case,
    reference_check,
)
from island.workflows.property_campaign import prepare, validate


@pytest.fixture
def manifest():
    return json.loads(Path("examples/validation/hexane_density_j120.json").read_text())


def rows(reference, count=3):
    return [
        {
            "size": size,
            "seed": seed,
            "status": "sampled",
            "metrics": {
                "density": {
                    "mean": reference["value"] + (seed - 1) * 0.0001,
                    "standard_error": 0.0002,
                }
            },
        }
        for size in (64, 128)
        for seed in range(count)
    ]


def test_missing_campaign_is_never_a_success(manifest, tmp_path):
    report = analyze(tmp_path, manifest, "tests/fixtures/j120/hexane-chris.pdf")
    assert report["status"] == "incomplete_or_inconclusive"
    assert not report["sampling_gate_passed"]
    assert report["physical_validation"] is False
    assert {r["status"] for r in report["cases"]} == {"missing"}


def test_statistical_completion_does_not_validate_a_force_field(manifest):
    reference = manifest["reference"]
    result = aggregate(rows(reference), reference)
    assert result["sampling_gate_passed"]
    assert result["physical_validation"] is False
    assert all(r["equivalence_supported"] for r in result["size_comparisons"])
    qualified = reference_check(reference, 293.15, 1)
    assert qualified["scope"] == "approximate_density_screening_only"
    assert not qualified["pressure_matched"]
    assert not qualified["uncertainty_available"]


def test_size_drift_and_replica_disagreement_are_not_pooled(manifest):
    reference = manifest["reference"]
    samples = rows(reference)
    for row in samples:
        if row["size"] == 128:
            row["metrics"]["density"]["mean"] += 0.03
    assert not aggregate(samples, reference)["sampling_gate_passed"]
    samples = rows(reference)
    samples[0]["metrics"]["density"]["mean"] += 0.01
    report = aggregate(samples, reference)
    assert report["groups"][0]["status"] == "replica_disagreement"
    assert not report["sampling_gate_passed"]


def test_replica_count_and_seed_independence(manifest):
    reference = manifest["reference"]
    assert not aggregate(rows(reference, 2), reference)["sampling_gate_passed"]
    samples = rows(reference)
    samples[0]["seed"] = samples[1]["seed"]
    with pytest.raises(ValueError, match="Repeated seeds"):
        aggregate(samples, reference)
    samples = rows(reference)
    samples[-1]["status"] = "budget_exhausted"
    assert not aggregate(samples, reference)["sampling_gate_passed"]


@pytest.mark.parametrize(
    "key,value",
    [
        ("unit", "kg/m3"),
        ("temperature_K", 298.15),
        ("source_sha256", "0"),
        ("uncertainty", -1),
    ],
)
def test_reference_state_and_units_are_mandatory(manifest, key, value):
    ref = manifest["reference"]
    ref[key] = value
    with pytest.raises(ValueError):
        reference_check(ref, 293.15, 1)


def test_bad_source_and_wrong_compound_rejected(manifest, tmp_path):
    source = tmp_path / "changed.pdf"
    source.write_bytes(b"not the cited source")
    with pytest.raises(ValueError, match="hash mismatch"):
        validate(manifest, source)
    manifest["reference"]["component"] = {"smiles": "CCCCC"}
    with pytest.raises(ValueError, match="chemical identity"):
        validate(manifest, "tests/fixtures/j120/hexane-chris.pdf")


def test_missing_production_and_failed_stationarity_stay_pending(manifest, tmp_path):
    recipe = manifest["cases"][0]["recipe"]
    (tmp_path / "status.json").write_text(json.dumps({"status": "running"}))
    (tmp_path / "equilibration.json").write_text(
        json.dumps(
            {
                "segments": 2,
                "assessment": {"failures": ["density:insufficient_sampling_or_drift"]},
            }
        )
    )
    result = analyze_case(tmp_path, recipe)
    assert result["status"] == "running"
    assert result["equilibration_failures"]
    assert "metrics" not in result


def test_real_sampling_diagnostics_reject_drift_and_correlation():
    rng = np.random.default_rng(831)
    policy = EquilibrationPolicy()
    assert series(0.66 + rng.normal(0, 0.002, 1600), policy)["status"] == "ok"
    assert series(np.linspace(0.55, 0.75, 1600), policy)["status"] != "ok"
    assert series(np.full(1600, 0.66), policy)["status"] != "ok"


def test_snapshot_is_immutable_and_resume_does_not_recapture(manifest, tmp_path):
    manifest["cases"] = manifest["cases"][:1]
    source = "tests/fixtures/j120/hexane-chris.pdf"
    directory = tmp_path / "campaign"
    # No fake MD: interpreter paths only exercise preparation/provenance checks.
    first = prepare(
        manifest, directory, source, lammps=sys.executable, packmol=sys.executable
    )
    assert (
        prepare(
            manifest, directory, source, lammps=sys.executable, packmol=sys.executable
        )
        == first
    )
    path = directory / "source/island/workflows/recipe.py"
    path.write_text(path.read_text() + "\n# edited\n")
    with pytest.raises(ValueError, match="Changed campaign source snapshot"):
        prepare(
            manifest, directory, source, lammps=sys.executable, packmol=sys.executable
        )


def test_changed_protocol_and_path_traversal_rejected(manifest):
    source = "tests/fixtures/j120/hexane-chris.pdf"
    changed = copy.deepcopy(manifest)
    changed["cases"][0]["recipe"]["md"]["temperature_k"] += 1
    with pytest.raises(ValueError, match="only in count and seed"):
        validate(changed, source)
    manifest["cases"][0]["name"] = "../outside"
    with pytest.raises(ValueError, match="safe directory"):
        validate(manifest, source)


def test_checkpoint_integrity_cannot_be_bypassed(tmp_path):
    from island.analysis.property_campaign import _verify_stage, digest

    (tmp_path / "checkpoint.json").write_text("{}")
    with pytest.raises(ValueError, match="Incomplete production"):
        _verify_stage(tmp_path)
    names = (
        "system.data",
        "system.params",
        "md.in",
        "result.json",
        "thermo.dat",
        "trajectory.lammpstrj",
    )
    for name in names:
        (tmp_path / name).write_text("original")
    manifest = {name: digest(tmp_path / name) for name in names}
    (tmp_path / "checkpoint.json").write_text(json.dumps(manifest))
    assert _verify_stage(tmp_path)
    (tmp_path / "thermo.dat").write_text("changed")
    with pytest.raises(ValueError, match="Changed or missing"):
        _verify_stage(tmp_path)


def test_invalid_reference_pressure_and_zero_uncertainty(manifest):
    reference = manifest["reference"]
    reference["pressure_kind"] = "specified"
    with pytest.raises(ValueError, match="reference pressure"):
        reference_check(reference, 293.15, 1)
    reference["pressure_atm"] = 1
    reference["uncertainty"] = 0.0005
    assert reference_check(reference, 293.15, 1)["scope"] == "matched_state_comparison"
    samples = rows(reference)
    samples[0]["metrics"]["density"]["standard_error"] = 0
    with pytest.raises(ValueError, match="uncertainty"):
        aggregate(samples, reference)


def test_missing_reference_retains_sampling_but_cannot_validate(manifest, tmp_path):
    data = rows(manifest["reference"])
    manifest["reference"] = None
    validate(manifest)
    assert aggregate(data, None)["sampling_gate_passed"]
    assert aggregate(data, None)["groups"][0]["reference_relative_error"] is None
    report = analyze(tmp_path, manifest)
    assert report["status"] == "reference_unavailable"
    assert not report["physical_validation"]
    assert not report["sampling_gate_passed"]
    prepare(
        manifest,
        tmp_path / "no-reference",
        lammps=sys.executable,
        packmol=sys.executable,
    )
