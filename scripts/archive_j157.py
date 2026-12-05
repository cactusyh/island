"""Archive and verify frozen-source J157 geometry and native MD acceptance.

The campaign contains source/, source-manifest.json, geometry/, native-md/ and
extended-md/. Source is exported before execution; each driver binds the loaded
package to its inventory both before and after execution. External parameter
libraries and executables are referenced by hashes, not redistributed.
"""

import argparse
import io
import json
import shutil
import tarfile
from hashlib import sha256
from pathlib import Path

import numpy as np

from scripts.validate_j157 import source_inventory


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def verify_files(root, files):
    for relative, expected in files.items():
        path = root / relative
        if path.is_symlink() or not path.resolve().is_relative_to(root.resolve()):
            raise ValueError("Invalid evidence path: " + relative)
        if digest(path) != expected:
            raise ValueError("Evidence content changed: " + relative)


def check_denominator(rows, expected):
    names = [r["case"] for r in rows]
    if len(names) != len(set(names)) or set(names) != set(expected):
        raise ValueError("Incomplete or duplicate case denominator")
    if any(r["status"] not in ("passed", "failed") for r in rows):
        raise ValueError("Unknown case status")


def verify_panel(directory, expected, sources, *, geometry=False):
    binding = load(directory / "provenance.json")
    if not binding["source_verified_after_run"] or binding["source_files"] != sources:
        raise ValueError("Panel execution source is not the frozen snapshot")
    rows = load(directory / "results.json")
    check_denominator(rows, expected)
    checked = 0
    for row in rows:
        work = directory / row["case"]
        if geometry:
            raw = load(work / "result.json")
            if raw != {k: v for k, v in row.items() if k != "case"}:
                raise ValueError("Geometry summary differs from raw result")
            if row["status"] == "passed":
                with np.load(work / "coordinates.npz") as arrays:
                    xyz = arrays["xyz"]
                if (
                    xyz.shape != (row["atoms"], 3)
                    or not np.isfinite(xyz).all()
                    or sha256(xyz.tobytes()).hexdigest() != row["coordinates_sha256"]
                    or not row["graph_preserved"]
                    or not row["exact_seed_replay"]
                ):
                    raise ValueError("Geometry coordinate/identity evidence changed")
                record = load(work / "conformation.json")
                if record["validation"]["clashes"] != 0:
                    raise ValueError("Successful geometry reports clashes")
                checked += 1
        elif row["status"] == "passed":
            result = load(work / "result.json")
            if result["status"] != "completed" or result["model"] != row["model"]:
                raise ValueError("MD summary differs from completed result")
            for stage in ("packing", "assignment", "field", "nvt", "npt", "production"):
                files = load(work / stage / "checkpoint.json")
                verify_files(work / stage, files)
                checked += len(files)
            if not row["resume"]:
                raise ValueError("Missing MD continuation verification")
    return rows, checked


def bundle(root, paths, target):
    members = {}
    with tarfile.open(target, "w:gz") as tar:
        for path in sorted(paths):
            if path.is_symlink():
                raise ValueError("Unexpected evidence symlink: " + str(path))
            relative = str(path.relative_to(root))
            content = path.read_bytes()
            members[relative] = sha256(content).hexdigest()
            info = tarfile.TarInfo(relative)
            info.size = len(content)
            info.mode = 0o644
            tar.addfile(info, io.BytesIO(content))
    return {"sha256": digest(target), "members": members}


def archive(campaign, destination):
    source_manifest = load(campaign / "source-manifest.json")
    verify_files(campaign / "source", source_manifest["files"])
    sources = source_inventory(campaign / "source")
    kinds = ("PE", "PEG", "PEEK", "block", "comb", "star")
    geometry, coordinates = verify_panel(
        campaign / "geometry",
        [
            f"{k}-dp{dp}-s{s}"
            for k in kinds
            for dp in (100, 500, 1000)
            for s in (2026, 2027)
        ],
        sources,
        geometry=True,
    )
    native, native_files = verify_panel(
        campaign / "native-md",
        [
            f"{k}-{ff}"
            for k in ("PE", "block", "star", "comb")
            for ff in ("gaff", "gaff2", "opls", "pcff")
        ],
        sources,
    )
    extended, extended_files = verify_panel(
        campaign / "extended-md",
        ["block-opls", "comb-opls"],
        sources,
    )
    destination.mkdir(parents=True, exist_ok=False)
    inventories = {}
    for name in ("geometry", "native-md", "extended-md"):
        root = campaign / name
        inventories[name + "-raw.tar.gz"] = bundle(
            root,
            [p for p in root.rglob("*") if p.is_file()],
            destination / (name + "-raw.tar.gz"),
        )
    inventories["frozen-source.tar.gz"] = bundle(
        campaign / "source",
        [campaign / "source" / p for p in source_manifest["files"]],
        destination / "frozen-source.tar.gz",
    )
    for path in campaign.iterdir():
        if path.is_file() and path.suffix in (".json", ".log", ".txt", ".xml"):
            shutil.copyfile(path, destination / path.name)
    summary = {
        "schema": "island.j157.completion.v1",
        "source_commit": source_manifest["commit"],
        "geometry": geometry,
        "native_md": native,
        "extended_opls_md": extended,
        "geometry_passed": sum(r["status"] == "passed" for r in geometry),
        "native_md_passed": sum(r["status"] == "passed" for r in native),
        "extended_opls_passed": sum(r["status"] == "passed" for r in extended),
        "verified_coordinates": coordinates,
        "verified_md_checkpoint_files": native_files + extended_files,
        "physical_validation": "unmeasured",
    }
    write(destination / "results.json", summary)
    write(destination / "archive-manifest.json", inventories)
    write(
        destination / "receipt.json",
        {
            "files": {p.name: digest(p) for p in sorted(destination.iterdir())},
            "omitted": "External force-field libraries and engine executables",
        },
    )
    verify_archive(destination)
    return summary


def verify_archive(root):
    verify_files(root, load(root / "receipt.json")["files"])
    checked = 0
    for name, record in load(root / "archive-manifest.json").items():
        if digest(root / name) != record["sha256"]:
            raise ValueError("Archive content changed: " + name)
        with tarfile.open(root / name) as tar:
            members = tar.getmembers()
            if len(members) != len(record["members"]) or {
                m.name for m in members
            } != set(record["members"]):
                raise ValueError("Archive member inventory changed")
            for member in members:
                if not member.isfile():
                    raise ValueError("Unexpected archive member type")
                if (
                    sha256(tar.extractfile(member).read()).hexdigest()
                    != record["members"][member.name]
                ):
                    raise ValueError("Archive member content changed: " + member.name)
                checked += 1
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("destination", type=Path, nargs="?")
    args = parser.parse_args()
    if args.destination is None:
        print(json.dumps({"verified_archive_members": verify_archive(args.campaign)}))
    else:
        report = archive(args.campaign, args.destination)
        print(json.dumps({k: v for k, v in report.items() if not isinstance(v, list)}))


if __name__ == "__main__":
    main()
