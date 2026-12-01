"""Good-looking means cannot qualify undersampled or size-sensitive liquids."""

import json

import pytest

from scripts.qualify_j145_silicon import SEEDS, SIZES, summarize


def campaign(root, status="ok", larger=0.7584):
    for family in ("pcff", "opls"):
        for size in SIZES:
            for seed in SEEDS:
                path = root / f"{family}-{size}" / f"hmds-298-{seed}"
                path.mkdir(parents=True, exist_ok=True)
                record = {
                    "molecules": size,
                    "seed": seed,
                    "temperature_K": 298,
                    "field_sha256": {"source": family},
                    "protocol": {"production_steps": 200000},
                    "density": {
                        "mean": 0.7584 if size == 24 else larger,
                        "status": status,
                    },
                    "hvap_kJ_mol": {"mean": 37.4, "status": status},
                }
                (path / "result.json").write_text(json.dumps(record))


def test_sampling_and_finite_size_gates(tmp_path):
    campaign(tmp_path)
    assert all(r["density"]["qualified"] for r in summarize(tmp_path)["groups"])
    campaign(tmp_path, status="insufficient")
    assert not any(r["density"]["qualified"] for r in summarize(tmp_path)["groups"])
    campaign(tmp_path, larger=0.79)
    assert not any(r["density"]["qualified"] for r in summarize(tmp_path)["groups"])


def test_replica_provenance_cannot_be_mixed(tmp_path):
    campaign(tmp_path)
    path = tmp_path / f"pcff-24/hmds-298-{SEEDS[0]}/result.json"
    row = json.loads(path.read_text())
    row["field_sha256"] = {"source": "different"}
    path.write_text(json.dumps(row))
    with pytest.raises(ValueError, match="different parameters"):
        summarize(tmp_path)
