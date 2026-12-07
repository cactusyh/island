"""Fixed reliability denominator and resumable case evidence contracts."""

import json

import pytest

from island.workflows.recipe import digest, write_json
from island.workflows.recipe_config import PolymerRecipe
from scripts.validate_j159_staged_reliability import (
    inventory,
    packing_metrics,
    recipes,
    verify_case,
)


def test_fixed_dp100_panel_has_independent_scales_and_uncapped_walltime():
    panel = recipes()
    assert len(panel) == 12
    assert {r["chains"] for r in panel.values()} == {6, 18}
    assert {r["seed"] for r in panel.values()} == {2026, 2027}
    for raw in panel.values():
        cfg = PolymerRecipe.from_dict(raw)
        assert cfg.polymer_spec().degree_of_polymerization == 100
        assert cfg.packing.packmol_timeout_seconds is None
        assert cfg.packing.batch_chains == 3
        assert cfg.packing.max_attempts == 2


@pytest.mark.parametrize("defect", [None, "result", "observation", "extra"])
def test_completed_case_reuse_checks_all_files_and_observations(tmp_path, defect):
    case = "PE-dp100-n6-s2026"
    run = tmp_path / "run" / case
    run.mkdir(parents=True)
    write_json(run / "benchmark-result.json", {"case": case, "status": "passed"})
    (tmp_path / "resources.jsonl").write_text("{}\n")
    write_json(
        tmp_path / f"case-receipt-{case}.json",
        {
            "files": inventory(run),
            "observations": {"resources.jsonl": digest(tmp_path / "resources.jsonl")},
            "peak_process_tree_rss_mib": 12.5,
        },
    )
    if defect == "result":
        write_json(run / "benchmark-result.json", {"case": case, "status": "failed"})
    elif defect == "observation":
        (tmp_path / "resources.jsonl").write_text('{"changed":true}\n')
    elif defect == "extra":
        (run / "extra.txt").write_text("unexpected")
    if defect:
        with pytest.raises(ValueError):
            verify_case(tmp_path, case)
    else:
        assert verify_case(tmp_path, case)["peak_process_tree_rss_mib"] == 12.5


def test_metrics_count_failed_and_rolled_back_work_without_duplicate_inputs(tmp_path):
    from island.workflows.recipe import checkpoint

    state = tmp_path / "packing-state"
    (state / "attempts").mkdir(parents=True)
    initial = state / "inputs/chain-00001"
    initial.mkdir(parents=True)
    write_json(initial / "record.json", {"build_seconds": 2.0})
    for n, status in enumerate(("accepted", "failed", "accepted")):
        with checkpoint(state / "attempts", f"attempt-{n:05d}") as (work, _):
            write_json(work / "attempt.json", {"rebuild_conformers": n > 0})
            write_json(
                work / "result.json",
                {
                    "status": status,
                    "seconds": 3.0,
                    "phase_seconds": {"placement": 1.0, "geometry_audit": 1.0},
                    **({"category": "geometry_conflict"} if status == "failed" else {}),
                },
            )
            chain = work / "chain-00001"
            chain.mkdir()
            write_json(chain / "record.json", {"build_seconds": 2.0})
    write_json(
        state / "progress.json",
        {"active": [{"directory": "attempt-00002"}], "rollbacks": [{}]},
    )
    result = packing_metrics(tmp_path)
    assert result["initial_conformers"] == 1
    assert result["completed_rebuilt_conformers"] == 2
    assert result["initial_build_seconds"] == 2.0
    assert result["phase_seconds"] == {"placement": 3.0, "geometry_audit": 3.0}
    assert result["rolled_back_accepted_seconds"] == 3.0
    assert result["failure_seconds"] == 3.0
    assert result["failure_categories"] == {"geometry_conflict": 1}
    assert json.dumps(result, allow_nan=False)
