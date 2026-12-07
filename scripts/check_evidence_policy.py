"""Reject new raw evidence in Git while retaining the historical evidence baseline."""

import argparse
import subprocess
from pathlib import Path

BASELINE = "5be433b97c8d9d08c91ac3899aee6e556da738c1"
LIMIT = 1024**2
RAW_SUFFIXES = {
    ".gz",
    ".xz",
    ".zip",
    ".tar",
    ".bz2",
    ".zst",
    ".7z",
    ".dump",
    ".lammpstrj",
    ".dcd",
    ".xtc",
    ".trr",
    ".restart",
    ".npz",
    ".npy",
    ".pkl",
    ".pickle",
}


def violation(path):
    if path.is_symlink():
        return "evidence indexes must not be symlinks"
    if path.stat().st_size > LIMIT:
        return "exceeds 1 MiB; store externally and commit its index"
    if path.suffix.lower() in RAW_SUFFIXES or b"\x00" in path.read_bytes():
        return "raw/binary evidence belongs in external storage"
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default=BASELINE)
    args = parser.parse_args()
    root = Path(
        subprocess.check_output(
            ["git", "rev-parse", "--show-toplevel"], text=True
        ).strip()
    )
    changed = subprocess.check_output(
        [
            "git",
            "diff",
            "--no-renames",
            "--name-only",
            "-z",
            "--diff-filter=AM",
            args.base,
            "--",
            "docs/evidence",
        ],
        cwd=root,
    )
    untracked = subprocess.check_output(
        [
            "git",
            "ls-files",
            "--others",
            "--exclude-standard",
            "-z",
            "--",
            "docs/evidence",
        ],
        cwd=root,
    )
    names = sorted({p.decode() for p in (changed + untracked).split(b"\0") if p})
    errors = []
    for name in names:
        reason = violation(root / name)
        if reason:
            errors.append(f"{name}: {reason}")
    if errors:
        raise SystemExit("\n".join(errors))
    print(
        f"Evidence policy passed: {len(names)} new/changed files; historical baseline retained"
    )


if __name__ == "__main__":
    main()
