"""Verify retained J114 artifacts without extracting archives (stdlib only)."""

import hashlib
import json
import subprocess
import tarfile
from pathlib import Path


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    root = Path(__file__).resolve().parent
    repo = root.parents[2]
    manifest = json.loads((root / "manifest.json").read_text())
    for name, expected in manifest["source_files_sha256"].items():
        data = subprocess.check_output(
            ["git", "show", manifest["implementation_commit"] + ":" + name], cwd=repo
        )
        if digest(data) != expected:
            raise ValueError(f"Implementation mismatch: {name}")
    for name, expected in manifest["files_sha256"].items():
        if digest((root / name).read_bytes()) != expected:
            raise ValueError(f"Artifact mismatch: {name}")
    total = 0
    for name, expected in manifest["archive_members_sha256"].items():
        with tarfile.open(root / name, "r:gz") as archive:
            actual = {
                member.name: digest(archive.extractfile(member).read())
                for member in archive.getmembers()
                if member.isfile()
            }
        if actual != expected:
            raise ValueError(f"Archive mismatch: {name}")
        total += len(actual)
    print(f"Verified {len(manifest['files_sha256'])} files and {total} archive members")


if __name__ == "__main__":
    main()
