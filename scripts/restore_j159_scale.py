"""Restore a verified scale archive, losslessly rejoining oversized raw files."""

import argparse
import shutil
import tarfile
from pathlib import Path

from scripts.archive_j157 import digest, load, verify_archive, verify_files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source, out = args.archive.resolve(), args.output.resolve()
    verify_archive(source)
    out.mkdir(parents=True, exist_ok=False)

    def target(name):
        path = out / name
        if not path.resolve().is_relative_to(out):
            raise ValueError("Archive path escapes output directory")
        return path

    seen = set()
    for archive in load(source / "archive-manifest.json"):
        with tarfile.open(source / archive) as tar:
            for member in tar:
                if not member.isfile() or member.name in seen:
                    raise ValueError("Duplicate or non-file archive member")
                seen.add(member.name)
                path = target(member.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as inp, path.open("xb") as stream:
                    shutil.copyfileobj(inp, stream)
    if (source / "reconstruction.json").exists():
        for name, record in load(source / "reconstruction.json").items():
            path = target(name)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                for part in record["parts"]:
                    with target(part).open("rb") as inp:
                        shutil.copyfileobj(inp, stream)
            if (
                path.stat().st_size != record["bytes"]
                or digest(path) != record["sha256"]
            ):
                raise ValueError("Reconstructed raw file differs: " + name)
            for part in record["parts"]:
                target(part).unlink()
    checkpoints = list((out / "run").rglob("checkpoint.json"))
    for path in checkpoints:
        verify_files(path.parent, load(path))
    for name in ("manifest.json", "results.json"):
        shutil.copyfile(source / name, out / name)
    shutil.copyfile(source / "campaign-receipt.json", out / "receipt.json")
    print("verified_restored_checkpoints", len(checkpoints))


if __name__ == "__main__":
    main()
