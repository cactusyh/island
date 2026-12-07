"""Archive a finished scale trial, including failures and per-stage trajectories."""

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
    parser.add_argument("--profile", type=Path)
    parser.add_argument("--log", type=Path, action="append", default=[])
    args = parser.parse_args()
    root, dest = args.trial.resolve(), args.destination.resolve()
    manifest, result, receipt = (
        load(root / f"{n}.json") for n in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(root / "manifest.json")
        or receipt["results_sha256"] != digest(root / "results.json")
        or result["status"] not in ("passed", "failed")
    ):
        raise ValueError("Incomplete or mismatched trial receipt")
    source = Path(manifest["provenance"]["source_root"])
    verify_files(source, manifest["provenance"]["source_files"])
    driver = manifest.get("driver_path", "scripts/validate_j159_scale.py")
    frozen = subprocess.run(
        ["git", "show", f"{args.commit}:{driver}"],
        cwd=source,
        check=True,
        capture_output=True,
    ).stdout
    if sha256(frozen).hexdigest() != manifest["driver_sha256"]:
        raise ValueError("Scale driver does not match frozen commit")
    run = root / "run"
    checkpoints = sorted(run.glob("*/checkpoint.json"))
    for path in checkpoints:
        verify_files(path.parent, load(path))
    if result["status"] == "passed":
        through = result.get("through", "npt")
        count = (
            len(manifest["recipe"]["compression"]["density_targets_g_cm3"])
            if through == "npt"
            else 0
            if through == "nvt"
            else int(through.rsplit("-", 1)[1])
        )
        expected = {"packing", "field", "assignment", "nvt"} | {
            f"compression-{i:04d}" for i in range(1, count + 1)
        }
        if through == "npt":
            expected.add("npt")
        if {p.parent.name for p in checkpoints} != expected:
            raise ValueError("Successful trial lacks the complete stage set")
        if {str(p.relative_to(run)): digest(p) for p in checkpoints} != result[
            "checkpoints"
        ]:
            raise ValueError("Final checkpoint inventory changed")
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
    invocation_results = []
    if (root / "invocations").exists():
        for invocation in sorted((root / "invocations").iterdir()):
            history = load(invocation / "receipt.json")
            if not history["source_verified_after_run"] or any(
                history[name + "_sha256"] != digest(invocation / filename)
                for name, filename in (
                    ("results", "results.json"),
                    ("request", "request.json"),
                    ("resources", "resources.jsonl"),
                )
            ):
                raise ValueError("Invocation receipt changed")
            item = load(invocation / "results.json")
            invocation_results.append(
                {
                    "invocation": invocation.name,
                    **{
                        k: item[k]
                        for k in (
                            "status",
                            "through",
                            "seconds",
                            "stages",
                            "peak_process_tree_rss_mib",
                        )
                    },
                }
            )
        inventory["invocations-raw.tar.gz"] = bundle(
            root,
            [p for p in (root / "invocations").rglob("*") if p.is_file()],
            dest / "invocations-raw.tar.gz",
        )
    if args.profile:
        inventory["assignment-profile.tar.gz"] = bundle(
            args.profile,
            [
                p
                for p in args.profile.rglob("*")
                if p.is_file() and "__pycache__" not in p.parts
            ],
            dest / "assignment-profile.tar.gz",
        )
    for name in ("manifest", "results", "receipt"):
        shutil.copyfile(
            root / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    for path in args.log:
        if (dest / path.name).exists():
            raise ValueError("Archive log name collision")
        shutil.copyfile(path, dest / path.name)
    summary = {
        "source_commit": args.commit,
        "status": result["status"],
        "through": result.get("through", "npt"),
        "seconds": result["seconds"],
        "seconds_scope": "latest_invocation"
        if invocation_results
        else "complete_trial",
        "invocations": invocation_results,
        "invocation_seconds_total": sum(r["seconds"] for r in invocation_results)
        if invocation_results
        else result["seconds"],
        "stages": result["stages"],
        "peak_process_tree_rss_mib": result["peak_process_tree_rss_mib"],
        "verified_checkpoint_files": sum(len(load(p)) for p in checkpoints),
        "endpoints": {
            p.parent.name: load(p.parent / "result.json")
            for p in checkpoints
            if (p.parent / "result.json").exists()
        },
    }
    write(dest / "summary.json", summary)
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
