"""Archive fixed-input minimization diagnostics, including nonconverged results."""

import argparse
import json
import shutil
from pathlib import Path

from island.workflows.recipe import digest, write_json
from scripts.archive_j157 import bundle, verify_archive, verify_files


def load(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--probe", type=Path)
    args = parser.parse_args()
    root, dest = args.trial.resolve(), args.destination.resolve()
    if dest.is_relative_to(Path(__file__).resolve().parents[1]):
        raise ValueError("Raw evidence must be outside the repository")
    manifest, results, receipt = (
        load(root / f"{n}.json") for n in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(root / "manifest.json")
        or receipt["results_sha256"] != digest(root / "results.json")
        or [r["case"] for r in results] != list(manifest["cases"])
    ):
        raise ValueError("Incomplete or changed campaign")
    source = Path(manifest["provenance"]["source_root"])
    verify_files(source, manifest["provenance"]["source_files"])
    verify_files(source, manifest["helper_sha256"])
    driver = source / "scripts/validate_j159_minimization.py"
    if digest(driver) != manifest["driver_sha256"]:
        raise ValueError("Validation driver changed")
    for row in results:
        if row["status"] == "completed":
            work = root / "run" / row["case"] / "minimization"
            if (
                load(work / "result.json") != row["result"]
                or digest(work / "checkpoint.json") != row["checkpoint_sha256"]
            ):
                raise ValueError("Case result differs from checkpoint")
        elif row["status"] != "engine_or_audit_error":
            raise ValueError("Unknown case status")
    checkpoints = list((root / "run").rglob("checkpoint.json")) + list(
        (root / "inputs").rglob("checkpoint.json")
    )
    for path in checkpoints:
        verify_files(path.parent, load(path))
    probe_summary = None
    if args.probe:
        probe = args.probe.resolve()
        pm, pr, pc = (
            load(probe / f"{n}.json") for n in ("manifest", "results", "receipt")
        )
        expected = [
            f"{sample}-pppm{accuracy:g}-shift{shifted}"
            for sample in ("small2026", "small2027")
            for accuracy in (1e-5, 1e-7)
            for shifted in (0, 1)
        ]
        if (
            not pc["source_verified_after_run"]
            or pc["completed"] != 8
            or pc["native_coordinate_evaluations"] != 72
            or pc["manifest_sha256"] != digest(probe / "manifest.json")
            or pc["results_sha256"] != digest(probe / "results.json")
            or [r["case"] for r in pr] != expected
            or pm["driver_sha256"]
            != digest(source / "scripts/probe_j159_energy_force.py")
        ):
            raise ValueError("Incomplete or changed energy-force probe")
        verify_files(source, pm["source_files"])
        verify_files(source, pm["helper_sha256"])
        for path in probe.rglob("checkpoint.json"):
            verify_files(path.parent, load(path))
        for row in pr:
            if load(probe / "run" / row["case"] / "result.json") != row:
                raise ValueError("Probe result differs from checkpoint")
        for sample, sha in pm["endpoints"].items():
            if sha != digest(
                root / "run" / f"{sample}-cg_baseline/minimization/checkpoint.json"
            ):
                raise ValueError("Probe endpoint differs from campaign")
        shutil.copytree(probe, root / "energy-force-probe")
        probe_summary = pr
    dest.mkdir(parents=True, exist_ok=False)
    files = [
        p
        for base in ("run", "inputs", "energy-force-probe", "probe-startup-failure")
        for p in (root / base).rglob("*")
        if p.is_file()
    ]
    files.extend(p for p in root.iterdir() if p.is_file())
    inventory = {
        "diagnostics-raw.tar.gz": bundle(root, files, dest / "diagnostics-raw.tar.gz")
    }
    frozen = root / "frozen-source"
    frozen.mkdir(exist_ok=False)
    source_files = (
        set(manifest["provenance"]["source_files"])
        | set(manifest["helper_sha256"])
        | {"scripts/validate_j159_minimization.py"}
        | {
            "scripts/archive_j159_minimization.py",
            "scripts/replay_j159_minimization.py",
        }
    )
    if args.probe:
        source_files.add("scripts/probe_j159_energy_force.py")
    for name in sorted(source_files):
        target = frozen / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, target)
    inventory["frozen-source.tar.gz"] = bundle(
        root,
        [p for p in frozen.rglob("*") if p.is_file()],
        dest / "frozen-source.tar.gz",
    )
    for name in ("manifest", "results", "receipt"):
        shutil.copyfile(
            root / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    completed = [r for r in results if r["status"] == "completed"]
    write_json(
        dest / "summary.json",
        {
            "cases": len(results),
            "diagnostics_completed": len(completed),
            "force_converged": sum(
                r["result"]["minimization"]["force_tolerance_reached"]
                for r in completed
            ),
            "geometry_passed": sum(
                r["initial_geometry"] == r["final_geometry"] == "passed"
                for r in completed
            ),
            "verified_checkpoints": len(checkpoints),
            "scope": manifest["scope"],
            "energy_force_probe": probe_summary,
            "rows": [
                {
                    "case": r["case"],
                    "status": r["result"]["status"],
                    "stop": r["result"]["minimization"]["stopping_criterion"],
                    "force_two_norm": r["result"]["minimization"][
                        "system_force_two_norm_kcal_mol_A"
                    ],
                    "rms_atomic_force": r["result"]["minimization"][
                        "rms_atomic_force_kcal_mol_A"
                    ],
                    "iterations": r["result"]["minimization"]["iterations"],
                    "seconds": r["result"]["seconds"],
                }
                for r in completed
            ],
        },
    )
    write_json(dest / "archive-manifest.json", inventory)
    write_json(
        dest / "receipt.json",
        {
            "files": {p.name: digest(p) for p in dest.iterdir()},
            "omitted": "External executable and force-field installations",
        },
    )
    print("verified_archive_members", verify_archive(dest))


if __name__ == "__main__":
    main()
