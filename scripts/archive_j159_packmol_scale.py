"""Archive completed packing diagnostics, preserving source pins and all failures."""

import argparse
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
    parser.add_argument("destination", type=Path)
    parser.add_argument(
        "--case",
        nargs=4,
        action="append",
        required=True,
        metavar=("LABEL", "DIRECTORY", "COMMIT", "DRIVER"),
    )
    parser.add_argument("--extra", type=Path, action="append", default=[])
    args = parser.parse_args()
    dest = args.destination.resolve()
    repo = Path(__file__).resolve().parents[1]
    checked = []
    for label, path, commit, driver in args.case:
        root = Path(path)
        receipt, manifest, result = (
            load(root / (name + ".json")) for name in ("receipt", "manifest", "results")
        )
        if (
            not receipt["source_verified_after_run"]
            or receipt["manifest_sha256"] != digest(root / "manifest.json")
            or receipt["results_sha256"] != digest(root / "results.json")
        ):
            raise ValueError("Incomplete or inconsistent receipt: " + label)
        if result["status"] == "running":
            raise ValueError("Cannot archive a running trial")
        verify_files(repo, manifest["provenance"]["source_files"])
        code = subprocess.run(
            ["git", "show", f"{commit}:{driver}"],
            cwd=repo,
            check=True,
            capture_output=True,
        ).stdout
        if sha256(code).hexdigest() != manifest["driver_sha256"]:
            raise ValueError("Driver does not match frozen commit: " + label)
        for checkpoint in root.rglob("checkpoint.json"):
            verify_files(checkpoint.parent, load(checkpoint))
        checked.append((label, root, commit, result))
    dest.mkdir(parents=True, exist_ok=False)
    inventory = {}
    summary = {}
    for label, root, commit, result in checked:
        inventory[label + "-raw.tar.gz"] = bundle(
            root,
            [p for p in root.rglob("*") if p.is_file()],
            dest / (label + "-raw.tar.gz"),
        )
        summary[label] = {"source_commit": commit, **result}
        if (root / "operator-stop.json").exists():
            note = load(root / "operator-stop.json")
            if result["status"] == "passed" or note["outcome"] != "censored":
                raise ValueError("Operator stop note conflicts with result: " + label)
            summary[label]["operator_stop"] = note
        for name in ("manifest", "results", "receipt"):
            (dest / (label + "-" + name + ".json")).write_bytes(
                (root / (name + ".json")).read_bytes()
            )
    for path in args.extra:
        if (dest / path.name).exists():
            raise ValueError("Extra artifact filename collision")
        (dest / path.name).write_bytes(path.read_bytes())
    write(dest / "summary.json", summary)
    write(dest / "archive-manifest.json", inventory)
    write(
        dest / "receipt.json",
        {"files": {p.name: digest(p) for p in dest.iterdir() if p.is_file()}},
    )
    print("verified_archive_members", verify_archive(dest))


if __name__ == "__main__":
    main()
