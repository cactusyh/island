"""Benchmark inputs, source contracts and complete-denominator accounting."""

import json
import time
from copy import deepcopy
from pathlib import Path

import pytest

from island.benchmarks.campaign import (
    load_result,
    run_job,
    tree_hash,
)
from island.benchmarks.panels import case, digest, historical, prospective
from island.benchmarks.report import summarize, transitions


def fixture():
    c = case("test", "one", {"psmiles": "*CC*", "dp": 4, "end_groups": [None, None]})
    job = {
        "id": "one",
        "case_index": 0,
        "case_sha256": c["case_sha256"],
        "model_key": "gaff",
        "contract": "radonpy_same_graph",
    }
    sources = {"gaff.json": "a" * 64}
    manifest = {
        "cases": [c],
        "jobs": [job],
        "models": {"gaff": {"family": "gaff", "source_sha256": sources}},
        "binding_sha256": "frozen",
        "assessment": {"md": "unmeasured"},
    }
    row = {
        "job_id": "one",
        "case_sha256": c["case_sha256"],
        "input_sha256": c["input_sha256"],
        "binding_sha256": "frozen",
        "panel": "test",
        "id": "one",
        "model_key": "gaff",
        "family": "gaff",
        "contract": "radonpy_same_graph",
        "seconds": 1,
        "role": "historical",
        "arms": {
            "island": {"assigned": True, "model": {"source_sha256": sources}},
            "native_radonpy": {"assigned": True, "source_sha256": sources},
        },
        "comparison": {"parameter_match": True},
    }
    return manifest, row


def test_dp_caps_and_chemical_inputs_have_distinct_identities():
    a = case("p", "x", {"psmiles": "*CC*", "dp": 3, "end_groups": [None, None]})
    b = case("p", "x", {"psmiles": "*CC*", "dp": 4, "end_groups": [None, None]})
    c = case("p", "x", {"psmiles": "*CC*", "dp": 3, "end_groups": ["*C", None]})
    assert len({r["input_sha256"] for r in (a, b, c)}) == 3
    with pytest.raises(ValueError):
        case("p", "x", {"psmiles": "*CC*", "dp": 3})
    with pytest.raises(ValueError):
        case("p", "x", {"smiles": "C", "psmiles": "*C*"})


def test_archived_panels_keep_their_separate_contracts():
    rows = historical(Path("docs/evidence/reference_assignment.csv.gz"))
    assert {
        p: sum(r["panel"] == p for r in rows) for p in {r["panel"] for r in rows}
    } == {"radon1077_dp3": 1077, "fixed982_dp4": 982, "polyjarvis_published": 611}
    for row in rows:
        if row["panel"] == "radon1077_dp3":
            assert row["spec"]["dp"] == 3
        if row.get("published_field", "").endswith("-ua"):
            assert row["spec"]["end_groups"] == ["*C", "*C"]


def test_prospective_panel_has_new_graph_roles_and_explicit_architectures():
    rows = prospective()
    assert len(rows) == 24 and len({r["case_sha256"] for r in rows}) == 24
    assert all(r["role"] == "prospective_graph_holdout" for r in rows)
    assert any(
        "branches" in r["spec"].get("polymer", {}) and r["spec"]["polymer"]["branches"]
        for r in rows
    )


def test_complete_panels_reject_missing_duplicate_changed_inputs_and_sources():
    manifest, row = fixture()
    report = summarize(manifest, [row])
    assert (
        report["complete"] and report["groups"]["test:gaff"]["parameter_matches"] == 1
    )
    assert report["md"] == report["physical_validation"] == "unmeasured"
    for rows, match in [([], "denominator"), ([row, row], "Duplicate")]:
        with pytest.raises(ValueError, match=match):
            summarize(manifest, rows)
    altered = deepcopy(row)
    altered["input_sha256"] = "bad"
    with pytest.raises(ValueError, match="input"):
        summarize(manifest, [altered])
    altered = deepcopy(row)
    altered["arms"]["island"]["model"]["source_sha256"] = {"other": "x"}
    with pytest.raises(ValueError, match="sources"):
        summarize(manifest, [altered])


def test_reference_success_sets_and_unmeasured_references_are_explicit():
    m, row = fixture()
    row["arms"]["island"] = {
        "assigned": False,
        "failure": {"categories": ["atom_typing"]},
    }
    report = summarize(m, [row])
    group = report["groups"]["test:gaff"]
    assert (
        group["reference_only"] == ["one"]
        and not group["reference_success_set_preserved"]
    )
    row["arms"].pop("native_radonpy")
    group = summarize(m, [row])["groups"]["test:gaff"]
    assert (
        group["reference_unmeasured"] == 1
        and not group["reference_success_set_preserved"]
    )


def test_reference_identity_and_family_cannot_change():
    m, row = fixture()
    altered = deepcopy(row)
    altered["arms"]["native_radonpy"]["source_sha256"] = {"wrong": "source"}
    with pytest.raises(ValueError, match="Reference sources"):
        summarize(m, [altered])
    altered = deepcopy(row)
    altered["family"] = "opls"
    with pytest.raises(ValueError, match="family"):
        summarize(m, [altered])
    altered = deepcopy(row)
    altered["arms"]["unrelated_reference"] = altered["arms"].pop("native_radonpy")
    with pytest.raises(ValueError, match="reference arm"):
        summarize(m, [altered])


def test_transition_comparisons_reject_changed_caps_and_denominators():
    _, row = fixture()
    old = deepcopy(row)
    new = deepcopy(row)
    new["arms"]["island"]["assigned"] = False
    assert transitions([old], [new])[0]["before"] is True
    new["input_sha256"] = "changed"
    with pytest.raises(ValueError, match="DP/caps"):
        transitions([old], [new])
    with pytest.raises(ValueError, match="denominators"):
        transitions([old], [])


def test_mutated_result_payload_cannot_be_reused(tmp_path):
    m, row = fixture()
    p = tmp_path / "result.json"
    p.write_text(json.dumps({"result": row, "sha256": digest(row)}))
    assert load_result(p, m["jobs"][0], "frozen") == row
    envelope = json.loads(p.read_text())
    envelope["result"]["arms"]["island"]["assigned"] = False
    p.write_text(json.dumps(envelope))
    with pytest.raises(ValueError, match="checksum"):
        load_result(p, m["jobs"][0], "frozen")


def test_generated_bytecode_does_not_change_frozen_source_identity(tmp_path):
    (tmp_path / "code.py").write_text("x=1\n")
    before = tree_hash(tmp_path)
    (tmp_path / "__pycache__").mkdir()
    (tmp_path / "__pycache__/code.pyc").write_bytes(b"cache")
    assert tree_hash(tmp_path) == before
    (tmp_path / "code.py").write_text("x=2\n")
    assert tree_hash(tmp_path) != before


def test_timeout_preserves_completed_arm_and_kills_detached_child(tmp_path):
    import psutil

    m, _row = fixture()
    m.update(timeout_seconds=1, models={"gaff": {"family": "gaff"}})
    source = tmp_path / "source/island/benchmarks"
    source.mkdir(parents=True)
    (source.parent / "__init__.py").write_text("")
    (source / "__init__.py").write_text("")
    script = """import json,subprocess,sys,time
from pathlib import Path
root=Path(sys.argv[2]);work=root/'jobs'/sys.argv[3]
child=subprocess.Popen([sys.executable,'-c','import time;time.sleep(20)'],start_new_session=True)
(work/'child.pid').write_text(str(child.pid))
(work/'partial-arms.json').write_text(json.dumps({'island':{'assigned':True,'marker':'completed'}}))
time.sleep(20)
"""
    (source / "__main__.py").write_text(script)
    result = run_job(tmp_path, m, m["jobs"][0])
    assert result["arms"]["island"]["assigned"] is True
    assert result["job_failure"]["exit_code"] == "timeout"
    pid = int((tmp_path / "jobs/one/child.pid").read_text())
    for _ in range(20):
        if (
            not psutil.pid_exists(pid)
            or psutil.Process(pid).status() == psutil.STATUS_ZOMBIE
        ):
            break
        time.sleep(0.02)
    assert (
        not psutil.pid_exists(pid)
        or psutil.Process(pid).status() == psutil.STATUS_ZOMBIE
    )


def test_interrupted_attempt_is_archived_before_retry(tmp_path):
    m, _ = fixture()
    m.update(timeout_seconds=5, models={"gaff": {"family": "gaff"}})
    source = tmp_path / "source/island/benchmarks"
    source.mkdir(parents=True)
    (source.parent / "__init__.py").write_text("")
    (source / "__init__.py").write_text("")
    (source / "__main__.py").write_text("raise SystemExit(7)\n")
    work = tmp_path / "jobs/one"
    work.mkdir(parents=True)
    stale = {"island": {"assigned": True, "marker": "previous attempt"}}
    (work / "partial-arms.json").write_text(json.dumps(stale))
    result = run_job(tmp_path, m, m["jobs"][0])
    assert result["arms"]["island"]["assigned"] is False
    assert result["job_failure"]["exit_code"] == 7
    archived = list((tmp_path / "interrupted/one").glob("*/partial-arms.json"))
    assert len(archived) == 1 and json.loads(archived[0].read_text()) == stale
    # A completed failure is a reusable observation, not an implicit retry.
    (source / "__main__.py").write_text("raise AssertionError('must not rerun')\n")
    assert run_job(tmp_path, m, m["jobs"][0]) == result


def test_resume_refuses_changed_source_or_runtime(tmp_path):
    import sys

    from island.benchmarks.campaign import runtime_versions, verify
    from island.forcefields._assignment_cache import file_hash

    source = tmp_path / "source"
    source.mkdir()
    code = source / "example.py"
    code.write_text("x=1\n")
    m = {
        "environment": {
            "python_sha256": file_hash(sys.executable),
            **runtime_versions(),
        },
        "source_files": {"source": tree_hash(source)},
    }

    def save():
        m["binding_sha256"] = digest(
            {k: v for k, v in m.items() if k != "binding_sha256"}
        )
        (tmp_path / "manifest.json").write_text(json.dumps(m))

    save()
    assert verify(tmp_path) == m
    code.write_text("x=2\n")
    with pytest.raises(ValueError, match="Frozen source"):
        verify(tmp_path)
    code.write_text("x=1\n")
    m["environment"]["rdkit"] = "different"
    save()
    with pytest.raises(ValueError, match="runtime dependency"):
        verify(tmp_path)


def test_upstream_pin_is_checked_before_mapping(tmp_path):
    from island.benchmarks.campaign import UPSTREAM_SHA256, verify_upstream

    for relative in UPSTREAM_SHA256:
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("modified source")
    with pytest.raises(ValueError, match="Pinned upstream"):
        verify_upstream([], tmp_path)


def test_history_preserves_explicit_metadata_for_molecular_challenges():
    # Molecular challenge records also carry an explicit legacy dp=4 field.
    # Retain it in the identity even though no repeat expansion uses that value.
    import gzip

    from island.benchmarks.report import compare_history

    rows = []
    root = Path("docs/evidence")
    with gzip.open(root / "phase_4j149/combined-results.jsonl.gz", "rt") as handle:
        for line in handle:
            r = json.loads(line)
            spec = {
                k: r[k]
                for k in ("psmiles", "smiles", "polymer", "dp", "end_groups")
                if k in r
            }
            if "psmiles" in spec:
                spec.update(
                    dp=r.get("dp", 4), end_groups=r.get("end_groups", [None, None])
                )
            row = {
                "panel": {"fixed982": "fixed982_dp4", "challenge": "challenge34"}[
                    r["panel"]
                ],
                "id": r["id"],
                "family": r["field"],
                "input_sha256": digest(spec),
                "arms": {"island": {"assigned": bool(r["strict"])}},
            }
            rows.append(row)
    # GAFF has the same input contracts; use the historical observations directly.
    with gzip.open(root / "phase_4j143/gaff-results.jsonl.gz", "rt") as handle:
        for line in handle:
            r = json.loads(line)
            matching = next(
                row for row in rows if row["id"] == r["id"] and row["family"] == "pcff"
            )
            rows.append(
                {
                    **matching,
                    "family": r["family"],
                    "arms": {"island": {"assigned": bool(r["island_assigned"])}},
                }
            )
    result = compare_history({"binding_sha256": "historical"}, rows, root)
    assert len(rows) == 4064 and result["changes"] == []


def test_native_evidence_must_match_successful_observation(tmp_path):
    from hashlib import sha256

    from scripts.archive_j156 import verify_artifacts

    work = tmp_path / "jobs/one"
    work.mkdir(parents=True)
    path = work / "island-parameters.json"
    payload = b'{"atoms": [1, 2]}'
    path.write_bytes(payload + b"\n")
    row = {
        "job_id": "one",
        "contract": "radonpy_same_graph",
        "arms": {
            "island": {
                "assigned": True,
                "parameter_sha256": sha256(payload).hexdigest(),
            }
        },
    }
    assert verify_artifacts(tmp_path, [row]) == 1
    path.write_bytes(b'{"atoms": [9]}\n')
    with pytest.raises(ValueError, match="artifact changed"):
        verify_artifacts(tmp_path, [row])
