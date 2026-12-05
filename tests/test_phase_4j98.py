from pathlib import Path

from island.forcefields.capabilities import benchmark


def test_archived_coverage_and_evidence_levels():
    b = benchmark(Path(__file__).resolve().parents[1] / "docs/evidence")
    assert b["linear"]["pcff"] == {"assigned": 678, "strict": 646, "total": 982}
    assert b["published_positive"] == {"assigned": 611, "total": 611}
    assert b["missing_increments"]["pcff"]["c_1,na"] == 232
    assert len(b["fixed_graph_md"]) == 12 and len(b["periodic_epoxy"]) == 7

    assert b["md_runs_by_architecture"] == {
        "branched_block": 2,
        "branch": 3,
        "block": 7,
    }
    assert b["current_graph_assignment_source"] == "phase_4j156/summary.json.gz"
    current = b["current_graph_assignment"]
    assert current["groups"]["fixed982:pcff"]["assigned"] == 940
    assert current["groups"]["fixed982:opls"]["assigned"] == 708
    assert (
        current["models"]["opls"]["model"]["id"]
        == "opls-tertiary-carbamate-research-v1"
    )
    assert current["physical_validation"] == "unmeasured"


def test_incomplete_latest_campaign_cannot_silently_fall_back(tmp_path):
    import gzip
    import json

    import pytest

    from island.forcefields.capabilities import current_graph_benchmark

    latest = tmp_path / "phase_4j156"
    latest.mkdir()
    with gzip.open(latest / "summary.json.gz", "wt") as handle:
        json.dump({"complete": False}, handle)
    with gzip.open(latest / "manifest.json.gz", "wt") as handle:
        json.dump({}, handle)
    with pytest.raises(ValueError, match="incomplete"):
        current_graph_benchmark(tmp_path)


def test_legacy_evidence_retains_explicit_source(tmp_path):
    import json

    from island.forcefields.capabilities import current_graph_benchmark

    assert current_graph_benchmark(tmp_path) == (None, None)
    old = tmp_path / "phase_4j149"
    old.mkdir()
    (old / "four-field-coverage.json").write_text(json.dumps({"groups": {}}))
    assert current_graph_benchmark(tmp_path) == (
        {"groups": {}},
        "phase_4j149/four-field-coverage.json",
    )
