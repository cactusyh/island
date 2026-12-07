"""Index and retrieve immutable evidence archives stored outside the source tree."""

import argparse
import json
import shutil
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote, unquote, urlsplit
from urllib.request import urlopen

from scripts.archive_j157 import load, verify_archive, write

SCHEMA = "island.external-evidence.v1"
REPOSITORY = Path(__file__).resolve().parents[1]
SUMMARY_FILES = (
    "summary.json",
    "results.json",
    "campaign-receipt.json",
)


def fingerprint(path):
    hasher = sha256()
    size = 0
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            hasher.update(chunk)
            size += len(chunk)
    return {"bytes": size, "sha256": hasher.hexdigest()}


def filename(name):
    if (
        not isinstance(name, str)
        or not name
        or name in (".", "..")
        or "/" in name
        or "\\" in name
        or "\x00" in name
    ):
        raise ValueError("Expected a plain archive filename")
    return name


def location(uri):
    parts = urlsplit(uri)
    if parts.query or parts.fragment or parts.username or parts.password:
        raise ValueError("Storage URI must not contain credentials, query or fragment")
    if parts.scheme == "file":
        if parts.netloc or not Path(unquote(parts.path)).is_absolute():
            raise ValueError("File storage requires an absolute local path")
    elif parts.scheme != "https" or not parts.hostname:
        raise ValueError("Storage URI must use file or https")
    return parts


def check_record(record):
    if (
        not isinstance(record, dict)
        or type(record.get("bytes")) is not int
        or record["bytes"] < 0
        or not isinstance(record.get("sha256"), str)
        or len(record["sha256"]) != 64
        or any(c not in "0123456789abcdef" for c in record["sha256"])
    ):
        raise ValueError("Invalid evidence size or SHA256")


def read_index(path):
    index = load(path)
    if index.get("schema") != SCHEMA or not index.get("files"):
        raise ValueError("Unsupported or empty external evidence index")
    location(index["base_uri"])
    if not {"receipt.json", "archive-manifest.json"} <= index["files"].keys():
        raise ValueError("Index lacks archive verification metadata")
    for name, record in index["files"].items():
        filename(name)
        check_record(record)
    return index


def verify_directory(root, files):
    actual = {p.name for p in root.iterdir()}
    if actual != set(files):
        raise ValueError("External archive file inventory differs")
    for name, record in files.items():
        path = root / filename(name)
        if path.is_symlink() or not path.is_file() or fingerprint(path) != record:
            raise ValueError("External evidence changed: " + name)
    # Validate metadata paths before handing the directory to the legacy verifier.
    receipt = load(root / "receipt.json")
    inventory = load(root / "archive-manifest.json")
    for name in set(receipt["files"]) | set(inventory):
        filename(name)
        if name not in files:
            raise ValueError("Archive metadata references an unindexed file")
    if not set(inventory) <= set(receipt["files"]):
        raise ValueError("Archive receipt omits payloads")
    return verify_archive(root)


def create_index(archive, catalog):
    archive, catalog = archive.resolve(), catalog.resolve()
    if archive.is_relative_to(REPOSITORY):
        raise ValueError("Raw archive must be stored outside the source repository")
    if catalog.exists() or catalog.is_relative_to(archive):
        raise ValueError("Catalog must be new and outside the raw archive")
    files = {}
    for path in sorted(archive.iterdir()):
        filename(path.name)
        if path.is_symlink() or not path.is_file():
            raise ValueError("Archive must contain only regular files")
        files[path.name] = fingerprint(path)
    members = verify_directory(archive, files)
    index = {
        "schema": SCHEMA,
        "base_uri": archive.as_uri(),
        "access": "shared-filesystem; requires access to the recorded mount",
        "files": files,
        "total_bytes": sum(r["bytes"] for r in files.values()),
        "verified_archive_members": members,
    }
    catalog.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".evidence-index-", dir=catalog.parent) as tmp:
        staging = Path(tmp) / "catalog"
        staging.mkdir()
        write(staging / "external-evidence.json", index)
        for name in SUMMARY_FILES:
            source = archive / name
            if source.exists():
                if source.stat().st_size > 1024**2:
                    raise ValueError("Summary exceeds the 1 MiB repository limit")
                shutil.copyfile(source, staging / name)
                if fingerprint(staging / name) != files[name]:
                    raise ValueError("Summary changed during indexing")
        staging.rename(catalog)
    return index


def fetch(index_path, destination, base_uri=None):
    index = read_index(index_path)
    uri = base_uri if base_uri is not None else index["base_uri"]
    parts = location(uri)
    destination = destination.resolve()
    if destination.is_relative_to(REPOSITORY):
        raise ValueError("Retrieve raw evidence outside the source repository")
    if destination.exists():
        raise ValueError("Retrieval destination must be new")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".evidence-fetch-", dir=destination.parent) as tmp:
        staging = Path(tmp) / "archive"
        staging.mkdir()
        for name, record in index["files"].items():
            if parts.scheme == "file":
                source = Path(unquote(parts.path)) / name
                if source.is_symlink() or not source.is_file():
                    raise ValueError("Missing or nonregular evidence file: " + name)
                stream = source.open("rb")
            else:
                stream = urlopen(
                    uri.rstrip("/") + "/" + quote(name, safe=""), timeout=60
                )
                if urlsplit(stream.geturl()).scheme != "https":
                    stream.close()
                    raise ValueError("Evidence redirect must retain HTTPS")
            hasher = sha256()
            size = 0
            with stream, (staging / name).open("xb") as out:
                while chunk := stream.read(1024 * 1024):
                    size += len(chunk)
                    if size > record["bytes"]:
                        raise ValueError("Evidence exceeds indexed size: " + name)
                    hasher.update(chunk)
                    out.write(chunk)
            if size != record["bytes"] or hasher.hexdigest() != record["sha256"]:
                raise ValueError("Evidence size or SHA256 mismatch: " + name)
        members = verify_directory(staging, index["files"])
        if destination.exists():
            raise ValueError("Retrieval destination appeared during transfer")
        staging.rename(destination)
    return {"verified_archive_members": members, "files": len(index["files"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    index = commands.add_parser(
        "index", help="Verify external archive and write small catalog"
    )
    index.add_argument("archive", type=Path)
    index.add_argument("catalog", type=Path)
    retrieve = commands.add_parser(
        "fetch", help="Retrieve, hash-check and verify before accepting"
    )
    retrieve.add_argument("index", type=Path)
    retrieve.add_argument("destination", type=Path)
    retrieve.add_argument(
        "--base-uri", help="Relocated file/HTTPS mirror; hashes remain binding"
    )
    verify = commands.add_parser("verify")
    verify.add_argument("index", type=Path)
    verify.add_argument("archive", type=Path)
    args = parser.parse_args()
    if args.command == "index":
        result = create_index(args.archive, args.catalog)
        result = {k: v for k, v in result.items() if k != "files"}
    elif args.command == "fetch":
        result = fetch(args.index, args.destination, args.base_uri)
    else:
        index = read_index(args.index)
        result = {
            "verified_archive_members": verify_directory(args.archive, index["files"])
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
