"""Archive a complete J156 campaign without redistributing upstream field libraries."""

import argparse
import gzip
import json
import shutil
import tarfile
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from island.benchmarks.campaign import load_result, verify
from island.benchmarks.report import compare_history, summarize
from island.forcefields._assignment_cache import file_hash
from island.workflows.recipe import write_json


def verify_artifacts(root, rows):
    """Bind every successful observation back to its retained native files."""
    checked = 0
    for row in rows:
        work = Path(root) / "jobs" / row["job_id"]
        for arm, record in row["arms"].items():
            if record.get("assigned") is not True:
                continue
            expected = []
            if row["contract"] == "radonpy_same_graph":
                path = work / (arm + "-parameters.json")
                actual = sha256(path.read_bytes().removesuffix(b"\n")).hexdigest()
                expected.append((path, actual, record["parameter_sha256"]))
            else:
                directory = work if row["contract"] == "graph" else work / arm
                data = directory / (
                    "emc_build.data" if arm == "native_polyjarvis" else "system.data"
                )
                expected.append((data, file_hash(data), record["data_sha256"]))
                if "parameters_sha256" in record:
                    params = directory / "system.params"
                    expected.append(
                        (params, file_hash(params), record["parameters_sha256"])
                    )
            for path, actual, recorded in expected:
                if actual != recorded:
                    raise ValueError("Native result artifact changed: " + str(path))
                checked += 1
    return checked


def archive(campaign, destination, evidence):
    root = Path(campaign).resolve()
    manifest = verify(root)
    rows = [
        load_result(
            root / "jobs" / job["id"] / "result.json", job, manifest["binding_sha256"]
        )
        for job in manifest["jobs"]
    ]
    summary = summarize(manifest, rows)
    history = compare_history(manifest, rows, evidence)
    checked_artifacts = verify_artifacts(root, rows)
    out = Path(destination)
    out.mkdir(parents=True, exist_ok=False)
    for name, value in (
        ("manifest.json.gz", manifest),
        ("summary.json.gz", summary),
        ("history.json.gz", history),
    ):
        with gzip.open(out / name, "wt") as handle:
            json.dump(value, handle, indent=2, allow_nan=False)
            handle.write("\n")
    with gzip.open(out / "results.jsonl.gz", "wt") as handle:
        for row in sorted(rows, key=lambda r: r["job_id"]):
            handle.write(json.dumps(row, allow_nan=False) + "\n")
    panels = defaultdict(list)
    for row in rows:
        panels[row["panel"]].append(row["job_id"])
    members = {}
    for panel, jobs in sorted(panels.items()):
        archive_name = panel + "-native.tar.gz"
        inventory = {}
        with tarfile.open(out / archive_name, "w:gz") as bundle:
            for job_id in sorted(jobs):
                for path in sorted((root / "jobs" / job_id).rglob("*")):
                    if not path.is_file():
                        continue
                    relative = str(path.relative_to(root))
                    if path.is_symlink():
                        raise ValueError(
                            "Unexpected symlink in native evidence: " + relative
                        )
                    inventory[relative] = {
                        "sha256": file_hash(path),
                        "bytes": path.stat().st_size,
                    }
                    bundle.add(path, arcname=relative, recursive=False)
        members[archive_name] = inventory
    with gzip.open(out / "archive-members.json.gz", "wt") as handle:
        json.dump(members, handle, indent=2)
        handle.write("\n")
    # Keep the exact executed ISLAND snapshot even if postprocessing was fixed
    # after the campaign started. External dependencies remain hash inventories.
    with tarfile.open(out / "island-frozen-source.tar.gz", "w:gz") as bundle:
        for relative in manifest["source_files"]["source"]:
            bundle.add(root / "source" / relative, arcname=relative, recursive=False)
    import island.benchmarks.report as reporting

    write_json(
        out / "postprocessing.json",
        {
            "report_sha256": file_hash(reporting.__file__),
            "archive_script_sha256": file_hash(__file__),
            "executed_report_sha256": manifest["source_files"]["source"][
                "island/benchmarks/report.py"
            ],
            "note": "The historical-input comparison retains explicit dp/end_groups metadata for molecular challenge records. Frozen workers were not changed or rerun for this reporting correction.",
        },
    )
    for name in ("full-prepare.log", "full-run.log", "requirements-freeze.txt"):
        source = root.parent / name
        if source.exists():
            shutil.copyfile(source, out / name)
    write_json(
        out / "receipt.json",
        {
            "binding_sha256": manifest["binding_sha256"],
            "expected_jobs": len(manifest["jobs"]),
            "recorded_jobs": len(rows),
            "frozen_sources_verified": True,
            "result_bound_native_files_verified": checked_artifacts,
            "omitted": "Full external EMC libraries and RadonPy installation; use the manifest source hashes and pinned installers to reconstruct.",
            "files_sha256": {
                p.name: file_hash(p) for p in sorted(out.iterdir()) if p.is_file()
            },
        },
    )
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--evidence", type=Path, default=Path("docs/evidence"))
    args = parser.parse_args()
    summary = archive(args.campaign, args.destination, args.evidence)
    print(
        json.dumps({"complete": summary["complete"], "jobs": summary["recorded_jobs"]})
    )


if __name__ == "__main__":
    main()
