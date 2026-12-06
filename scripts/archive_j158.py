"""Validate and archive the completed fixed J158 packing panel."""

import argparse
import re
import shutil
from collections import Counter
from pathlib import Path

from scripts.archive_j157 import (
    bundle,
    digest,
    load,
    verify_archive,
    verify_files,
    write,
)
from scripts.validate_j158 import cases


def archive(panel, source, destination, commit, logs):
    manifest = load(panel / "manifest.json")
    receipt = load(panel / "receipt.json")
    rows = load(panel / "results.json")
    if (
        manifest["schema"] != "island.j158.packing_panel.v1"
        or not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(panel / "manifest.json")
        or receipt["results_sha256"] != digest(panel / "results.json")
    ):
        raise ValueError("Campaign provenance or receipts do not match")
    verify_files(source, manifest["source_files"])
    expected = {case["id"]: case for case in cases((100, 500))}
    if (
        {row["id"] for row in rows} != set(expected)
        or len(rows) != len(expected)
        or manifest["cases"] != list(expected.values())
        or receipt["cases"] != len(expected)
        or receipt["passed"] != sum(row["status"] == "passed" for row in rows)
    ):
        raise ValueError("Expected all 72 distinct fixed cases")
    checked = 0
    for row in rows:
        work = panel / row["id"]
        if (
            load(work / "case.json") != expected[row["id"]]
            or load(work / "result.json") != row
            or row["status"] not in ("passed", "failed")
        ):
            raise ValueError(f"Case observation does not match: {work.name}")
        if row["status"] == "passed":
            packed = work / "packing"
            if digest(packed / "checkpoint.json") != row["checkpoint_sha256"]:
                raise ValueError(f"Packing checkpoint changed: {work.name}")
            files = load(packed / "checkpoint.json")
            verify_files(packed, files)
            checked += len(files)
            audit = load(packed / "periodic-geometry.json")
            if audit != row["geometry"] or audit["status"] != "passed":
                raise ValueError(f"Missing accepted geometry: {work.name}")
        else:
            if not row["attempts"]:
                raise ValueError(f"Missing failed attempt evidence: {work.name}")
            failed = list(work.glob("failed-packing-*"))
            if not any(
                load(p / "packing-attempts.json") == row["attempts"] for p in failed
            ):
                raise ValueError(f"Failed attempt evidence differs: {work.name}")
    destination.mkdir(parents=True, exist_ok=False)
    inventory = {}
    for dp in (100, 500):
        name = f"dp{dp}-raw.tar.gz"
        paths = [
            path
            for case in expected.values()
            if case["dp"] == dp
            for path in (panel / case["id"]).rglob("*")
            if path.is_file()
        ]
        inventory[name] = bundle(panel, paths, destination / name)
    for name in ("manifest.json", "results.json", "receipt.json"):
        shutil.copyfile(
            panel / name,
            destination / (f"campaign-{name}" if name == "receipt.json" else name),
        )
    for path in logs:
        target = destination / path.name
        if target.exists():
            raise ValueError(f"Evidence filename collision: {path.name}")
        shutil.copyfile(path, target)
    write(
        destination / "summary.json",
        {
            "source_commit": commit,
            "counts": dict(
                sorted(
                    Counter(
                        f"{r['status']}:{r.get('category', 'geometry_accepted')}"
                        for r in rows
                    ).items()
                )
            ),
            "verified_packing_checkpoint_files": checked,
        },
    )
    write(destination / "archive-manifest.json", inventory)
    write(
        destination / "receipt.json",
        {
            "files": {
                path.name: digest(path)
                for path in sorted(destination.iterdir())
                if path.is_file()
            },
            "source_snapshot": commit,
        },
    )
    return verify_archive(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--log", action="append", type=Path, default=[])
    args = parser.parse_args()
    if re.fullmatch("[a-f0-9]{40}", args.commit) is None:
        parser.error("--commit requires the complete source commit SHA")
    print(archive(args.panel, args.source, args.destination, args.commit, args.log))


if __name__ == "__main__":
    main()
