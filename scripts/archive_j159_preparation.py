"""Archive a frozen preparation trial, including rejected or failed stages."""

import argparse
import shutil
import subprocess
from hashlib import sha256
from pathlib import Path

from scripts.archive_j157 import (
    bundle,
    digest,
    load,
    verify_archive,
    verify_files,
    write,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--driver-path")
    parser.add_argument("--log", type=Path, action="append", default=[])
    args = parser.parse_args()
    root, dest = args.trial.resolve(), args.destination.resolve()
    if dest.is_relative_to(Path(__file__).resolve().parents[1]):
        raise ValueError(
            "Raw preparation evidence must be stored outside the repository"
        )
    manifest, result, receipt = (
        load(root / f"{name}.json") for name in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(root / "manifest.json")
        or receipt["results_sha256"] != digest(root / "results.json")
        or result["status"] not in ("passed", "failed")
    ):
        raise ValueError("Incomplete trial receipt")
    source = Path(manifest["provenance"]["source_root"])
    verify_files(source, manifest["provenance"]["source_files"])
    candidates = (
        [args.driver_path]
        if args.driver_path
        else [
            "scripts/validate_j159_preparation.py",
            "scripts/validate_j160_preparation.py",
        ]
    )
    matched = False
    for path in candidates:
        frozen = subprocess.run(
            ["git", "show", f"{args.commit}:{path}"],
            cwd=source,
            capture_output=True,
            check=False,
        )
        if (
            frozen.returncode == 0
            and sha256(frozen.stdout).hexdigest() == manifest["driver_sha256"]
        ):
            matched = True
            break
    if not matched:
        raise ValueError("Frozen validation driver differs")
    verify_files(source / "scripts", manifest["helper_sha256"])
    run = root / "run"
    checkpoints = sorted(run.glob("*/checkpoint.json"))
    for checkpoint in checkpoints:
        verify_files(checkpoint.parent, load(checkpoint))
    if result["status"] == "passed":
        expected = {
            "packing",
            "field",
            "assignment",
            "nvt",
            "thermalization",
            "compression-0001",
            "compression-hold-0001",
            "compression-0002",
            "compression-hold-0002",
            "npt",
        }
        if {p.parent.name for p in checkpoints} != expected or {
            str(p.relative_to(run)): digest(p) for p in checkpoints
        } != result["checkpoints"]:
            raise ValueError("Successful preparation checkpoint inventory differs")
    dest.mkdir(parents=True, exist_ok=False)
    inventory = {}
    for directory in sorted(run.iterdir()):
        if directory.is_dir():
            name = directory.name + "-raw.tar.gz"
            inventory[name] = bundle(
                root, [p for p in directory.rglob("*") if p.is_file()], dest / name
            )
    inventory["run-metadata.tar.gz"] = bundle(
        root, [p for p in run.iterdir() if p.is_file()], dest / "run-metadata.tar.gz"
    )
    for name in ("manifest", "results", "receipt"):
        shutil.copyfile(
            root / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    for path in args.log:
        if (dest / path.name).exists():
            raise ValueError("Duplicate log name")
        shutil.copyfile(path, dest / path.name)
    write(
        dest / "summary.json",
        {
            "source_commit": args.commit,
            "status": result["status"],
            "seconds": result["seconds"],
            "minimization": result.get("minimization"),
            "holds": result.get("holds"),
            "endpoints": result.get("endpoints"),
            "equilibrium": "unmeasured",
            "physical_validation": "unmeasured",
        },
    )
    write(dest / "archive-manifest.json", inventory)
    write(
        dest / "receipt.json",
        {
            "files": {p.name: digest(p) for p in dest.iterdir() if p.is_file()},
            "source_snapshot": args.commit,
        },
    )
    print(verify_archive(dest))


if __name__ == "__main__":
    main()
