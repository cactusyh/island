"""Archive a frozen public staged-packing panel outside the source repository."""

import argparse
import shutil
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
    args = parser.parse_args()
    root, dest = args.trial.resolve(), args.destination.resolve()
    repo = Path(__file__).resolve().parents[1]
    if dest.is_relative_to(repo):
        raise ValueError("Raw evidence belongs outside the repository")
    manifest, results, receipt = (
        load(root / f"{k}.json") for k in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or digest(root / "manifest.json") != receipt["manifest_sha256"]
        or digest(root / "results.json") != receipt["results_sha256"]
        or [r["case"] for r in results] != manifest["cases"]
        or any(r["status"] not in ("passed", "failed") for r in results)
    ):
        raise ValueError("Incomplete panel receipt or denominator")
    source = Path(manifest["provenance"]["source_root"])
    verify_files(source, manifest["provenance"]["source_files"])
    driver = source / manifest.get(
        "driver_path", "scripts/validate_j159_public_staged.py"
    )
    if not driver.resolve().is_relative_to(source.resolve()):
        raise ValueError("Driver path escapes source tree")
    if digest(driver) != manifest["driver_sha256"]:
        raise ValueError("Validation driver changed")
    verify_files(source, manifest.get("helper_sha256", {}))
    if "recipes" in manifest:
        for row in results:
            case = row["case"]
            run = root / "run" / case
            case_receipt = load(root / f"case-receipt-{case}.json")
            if {
                p.relative_to(run).as_posix() for p in run.rglob("*") if p.is_file()
            } != set(case_receipt["files"]):
                raise ValueError("Case file inventory changed")
            verify_files(run, case_receipt["files"])
            verify_files(root, case_receipt["observations"])
            if row != {
                **load(run / "benchmark-result.json"),
                "peak_process_tree_rss_mib": case_receipt["peak_process_tree_rss_mib"],
            }:
                raise ValueError("Panel result differs from case receipt")
    checkpoints = list((root / "run").rglob("checkpoint.json"))
    for path in checkpoints:
        verify_files(path.parent, load(path))
    dest.mkdir(parents=True, exist_ok=False)
    inventory = {}
    for run in sorted((root / "run").iterdir()):
        name = run.name + "-raw.tar.gz"
        inventory[name] = bundle(
            root, [p for p in run.rglob("*") if p.is_file()], dest / name
        )
    metadata = [p for p in root.iterdir() if p.is_file()]
    inventory["trial-metadata.tar.gz"] = bundle(
        root, metadata, dest / "trial-metadata.tar.gz"
    )
    source_files = sorted(
        {source / p for p in manifest["provenance"]["source_files"]}
        | {source / p for p in manifest.get("helper_sha256", {})}
        | {driver}
    )
    # Prefix sources to avoid colliding with trial metadata on restoration.
    with_source = root / "frozen-source"
    with_source.mkdir(exist_ok=False)
    for path in source_files:
        target = with_source / path.relative_to(source)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    inventory["frozen-source.tar.gz"] = bundle(
        root,
        [p for p in with_source.rglob("*") if p.is_file()],
        dest / "frozen-source.tar.gz",
    )
    for name in ("manifest", "results", "receipt"):
        shutil.copyfile(
            root / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    write(
        dest / "summary.json",
        {
            "schema": "island.j159.public-staged.v1",
            "cases": len(results),
            "passed": sum(r["status"] == "passed" for r in results),
            "verified_checkpoints": len(checkpoints),
            "results": results,
            "scope": manifest["scope"],
        },
    )
    write(dest / "archive-manifest.json", inventory)
    write(
        dest / "receipt.json",
        {
            "files": {p.name: digest(p) for p in sorted(dest.iterdir())},
            "omitted": "External engine executables and force-field installations",
        },
    )
    print("verified_archive_members", verify_archive(dest))


if __name__ == "__main__":
    main()
