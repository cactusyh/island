"""Archive line-search, warm-start and restart diagnostics outside Git."""

import argparse
import json
import shutil
from pathlib import Path

from island.epoxy.dynamics import last_frame
from island.workflows.recipe import digest, write_json
from scripts.archive_j157 import bundle, verify_archive
from scripts.validate_j159_minimization import audit


def load(path):
    return json.loads(path.read_text())


def copy_part(source, target):
    shutil.copytree(source, target)
    manifest = load(target / "manifest.json")
    rows = load(target / "results.json")
    receipt = load(target / "receipt.json")
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(target / "manifest.json")
        or receipt["results_sha256"] != digest(target / "results.json")
        or len(rows) != len(manifest["cases"])
    ):
        raise ValueError("Incomplete diagnostic part: " + target.name)
    return manifest, rows


def audit_frame(root, sample, run, name):
    source = root / "inputs" / sample
    path = root / run / "minimization" / f"{name}.dump"
    _, xyz, box, _, _ = last_frame(path)
    return audit(source, xyz, box)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("line_panel", type=Path)
    parser.add_argument("sd_cg", type=Path)
    parser.add_argument("restarts", type=Path)
    parser.add_argument("trace", type=Path)
    parser.add_argument("original_campaign", type=Path)
    parser.add_argument("research", type=Path)
    parser.add_argument("trace_library", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    source = Path(__file__).resolve().parents[1]
    dest = args.destination.resolve()
    if dest.is_relative_to(source):
        raise ValueError("Raw evidence must be outside the repository")
    trial = dest.parent / (dest.name + "-trial")
    trial.mkdir(parents=True, exist_ok=False)
    line_manifest, line_rows = copy_part(
        args.line_panel.resolve(), trial / "line-panel"
    )
    _sd_manifest, sd_rows = copy_part(args.sd_cg.resolve(), trial / "sd-cg")
    _restart_manifest, restart_rows = copy_part(
        args.restarts.resolve(), trial / "restarts"
    )
    shutil.copytree(args.trace.resolve(), trial / "trace")
    shutil.copytree(args.research.resolve(), trial / "research")
    shutil.copyfile(args.trace_library.resolve(), trial / "trace-library.so")
    for sample in ("small2026", "small2027", "scale10944"):
        shutil.copytree(
            args.original_campaign.resolve() / "inputs" / sample,
            trial / "inputs" / sample,
        )
    trace_binding = load(trial / "trace/trace-binding.json")
    if trace_binding["trace_library_sha256"] != digest(trial / "trace-library.so"):
        raise ValueError("Trace library changed")
    if trace_binding["trace_source_sha256"] != digest(
        source / "scripts/j159_linesearch_trace.cpp"
    ):
        raise ValueError("Trace source changed")
    audits = {}
    for row in line_rows:
        audits[row["case"]] = {
            name: audit_frame(
                trial, row["sample"], f"line-panel/run/{row['case']}", name
            )
            for name in ("initial", "minimized")
        }
    for row in sd_rows:
        audits[row["case"]] = {
            "sd_initial": audit_frame(
                trial, row["sample"], f"sd-cg/run/{row['case']}/sd", "initial"
            ),
            "sd_minimized": audit_frame(
                trial, row["sample"], f"sd-cg/run/{row['case']}/sd", "minimized"
            ),
            "cg_initial": audit_frame(
                trial, row["sample"], f"sd-cg/run/{row['case']}/cg", "initial"
            ),
            "cg_minimized": audit_frame(
                trial, row["sample"], f"sd-cg/run/{row['case']}/cg", "minimized"
            ),
        }
    for row in restart_rows:
        audits[row["case"]] = {
            f"stage-{stage['stage']}": audit_frame(
                trial,
                row["case"],
                f"restarts/run/{row['case']}/stage-{stage['stage']:02d}",
                "minimized",
            )
            for stage in row["stages"]
        }
    write_json(trial / "audits.json", audits)
    source_files = set(line_manifest["source_files"])
    source_files.update(line_manifest["helper_sha256"])
    source_files.update(
        {
            "scripts/validate_j159_minimization.py",
            "scripts/validate_j159_linesearch.py",
            "scripts/validate_j159_sd_cg.py",
            "scripts/validate_j159_restarts.py",
            "scripts/trace_j159_linesearch.py",
            "scripts/j159_linesearch_trace.cpp",
            "scripts/archive_j159_linesearch.py",
            "scripts/replay_j159_linesearch.py",
        }
    )
    for name in sorted(source_files):
        target = trial / "frozen-source" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, target)
    write_json(
        trial / "manifest.json",
        {
            "schema": 1,
            "parts": {
                name: digest(trial / name / "manifest.json")
                for name in ("line-panel", "sd-cg", "restarts")
            },
            "source_files": {
                name: digest(source / name) for name in sorted(source_files)
            },
            "trace_library_sha256": digest(trial / "trace-library.so"),
            "scope": "line-search diagnosis; no MD or physical qualification",
        },
    )
    write_json(
        trial / "results.json",
        {
            "line_panel": line_rows,
            "sd_cg": sd_rows,
            "restarts": restart_rows,
        },
    )
    write_json(
        trial / "summary.json",
        {
            "line_search_cases": len(line_rows),
            "warm_start_cases": len(sd_rows),
            "restart_cases": len(restart_rows),
            "trace_line_calls": trace_binding["line_calls"],
            "trace_failure_code": trace_binding["failure_code"],
            "audited_endpoints": sum(len(v) for v in audits.values()),
            "force_converged": 0,
            "scope": "diagnostics only; equilibrium and physical validation unmeasured",
        },
    )
    write_json(
        trial / "receipt.json",
        {
            "source_verified_after_run": True,
            "manifest_sha256": digest(trial / "manifest.json"),
            "results_sha256": digest(trial / "results.json"),
            "summary_sha256": digest(trial / "summary.json"),
        },
    )
    dest.mkdir(parents=True, exist_ok=False)
    payloads = [p for p in trial.rglob("*") if p.is_file()]
    inventory = {
        "diagnostics-raw.tar.gz": bundle(
            trial, payloads, dest / "diagnostics-raw.tar.gz"
        )
    }
    write_json(dest / "archive-manifest.json", inventory)
    for name in ("manifest", "results", "summary", "receipt"):
        shutil.copyfile(
            trial / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    write_json(
        dest / "receipt.json",
        {
            "files": {p.name: digest(p) for p in dest.iterdir()},
            "omitted": "LAMMPS and compiler installations",
        },
    )
    print("verified_archive_members", verify_archive(dest))


if __name__ == "__main__":
    main()
