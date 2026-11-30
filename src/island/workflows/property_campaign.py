"""Run immutable source snapshots of independent density-screening recipes."""

import argparse
import fcntl
import importlib.metadata
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from island.analysis.property_campaign import (
    _signature,
    analyze,
    digest,
    reference_check,
)
from island.workflows.recipe import write_json
from island.workflows.recipe_config import PolymerRecipe


def validate(manifest, reference_file=None):
    if manifest.get("schema") != 1 or not manifest.get("cases"):
        raise ValueError("A schema 1 campaign with explicit cases is required")
    signatures, names = [], []
    for case in manifest["cases"]:
        name = case["name"]
        if not isinstance(name, str) or not re.fullmatch(
            r"[A-Za-z0-9][A-Za-z0-9_-]*", name
        ):
            raise ValueError("Case names must be safe directory basenames")
        names.append(name)
        PolymerRecipe.from_dict(case["recipe"])
        signatures.append(_signature(case["recipe"]))
    if len(set(names)) != len(names) or len({(s[0], s[1]) for s in signatures}) != len(
        signatures
    ):
        raise ValueError("Duplicate case names or replica seeds within a size")
    if len({s[2] for s in signatures}) != 1:
        raise ValueError("Campaign recipes must differ only in count and seed")
    reference = manifest.get("reference")
    if reference is not None:
        recipe = manifest["cases"][0]["recipe"]
        component = {
            k: v
            for k, v in recipe["components"][0].items()
            if k not in ("count", "name")
        }
        if (
            reference.get("component") != component
            or reference_file is None
            or digest(reference_file) != reference["source_sha256"]
        ):
            raise ValueError(
                "Reference chemical identity or original source hash mismatch"
            )
        md = recipe["md"]
        reference_check(
            reference, md.get("temperature_k", 300), md.get("pressure_atm", 1)
        )
    tolerance = manifest.get("size_relative_tolerance", 0.02)
    if type(tolerance) not in (int, float) or not 0 < tolerance < 1:
        raise ValueError("Prespecify a valid size equivalence tolerance")


def prepare(
    manifest, directory, reference_file=None, *, lammps="lmp", packmol="packmol"
):
    validate(manifest, reference_file)
    directory = Path(directory).resolve()
    if directory.exists() and any(
        p.name != ".campaign.lock" for p in directory.iterdir()
    ):
        saved = json.loads((directory / "campaign.json").read_text())
        if saved != manifest or (
            manifest.get("reference") is not None
            and digest(reference_file) != digest(directory / "reference.source")
        ):
            raise ValueError("Campaign or reference changed on resume")
        binding = json.loads((directory / "binding.json").read_text())
        for name, expected in binding["snapshot_sha256"].items():
            path = (directory / name).resolve()
            if not path.is_relative_to(directory) or digest(path) != expected:
                raise ValueError("Changed campaign source snapshot: " + name)
        for name, command in (
            ("lammps", lammps),
            ("packmol", packmol),
            ("python", sys.executable),
        ):
            executable = shutil.which(os.fspath(command))
            if (
                not executable
                or digest(executable) != binding["executables"][name]["sha256"]
            ):
                raise ValueError("Changed campaign executable: " + name)
        if _versions() != binding["package_versions"]:
            raise ValueError("Changed campaign Python dependencies")
        return binding
    directory.mkdir(parents=True, exist_ok=True)
    executables = {}
    for name, command in (
        ("lammps", lammps),
        ("packmol", packmol),
        ("python", sys.executable),
    ):
        executable = shutil.which(os.fspath(command))
        if executable is None:
            raise FileNotFoundError("Missing campaign executable: " + name)
        executable = Path(executable).resolve()
        executables[name] = {"path": str(executable), "sha256": digest(executable)}
    source = Path(__file__).resolve().parents[1]
    shutil.copytree(
        source,
        directory / "source/island",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    if manifest.get("reference") is not None:
        shutil.copyfile(reference_file, directory / "reference.source")
    (directory / "recipes").mkdir()
    for case in manifest["cases"]:
        write_json(directory / "recipes" / (case["name"] + ".json"), case["recipe"])
    write_json(directory / "campaign.json", manifest)
    binding = {
        "executables": executables,
        "package_versions": _versions(),
        "snapshot_sha256": {
            str(p.relative_to(directory)): digest(p)
            for base in ("source", "recipes")
            for p in sorted((directory / base).rglob("*"))
            if p.is_file()
        },
        "source_policy": "Run copied island source; external executable hashes, dependency versions and recipe field hashes remain explicit",
    }
    write_json(directory / "binding.json", binding)
    return binding


def _versions():
    versions = {"python": sys.version}
    for package in ("numpy", "rdkit", "emc-pypi"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = "metadata_unavailable"
    return versions


def run(
    manifest, directory, reference_file, *, lammps="lmp", packmol="packmol", workers=3
):
    if type(workers) is not int or workers < 1:
        raise ValueError("Positive worker count required")
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".campaign.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        binding = prepare(
            manifest, directory, reference_file, lammps=lammps, packmol=packmol
        )
        runtime = binding["executables"]
        environment = {
            **os.environ,
            "PYTHONPATH": str(directory / "source")
            + os.pathsep
            + os.environ.get("PYTHONPATH", ""),
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
        }

        def execute(case):
            name = case["name"]
            with (directory / (name + ".log")).open("a") as log:
                process = subprocess.run(
                    [
                        runtime["python"]["path"],
                        "-m",
                        "island.workflows.recipe",
                        str(directory / "recipes" / (name + ".json")),
                        str(directory / name),
                        "--lammps",
                        runtime["lammps"]["path"],
                        "--packmol",
                        runtime["packmol"]["path"],
                    ],
                    cwd=directory / "source",
                    env=environment,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=False,
                )
            row = {"name": name, "exit_code": process.returncode}
            write_json(directory / (name + ".execution.json"), row)
            return row

        with ThreadPoolExecutor(workers) as pool:
            results = list(pool.map(execute, manifest["cases"]))
        write_json(directory / "runs.json", results)
        result = analyze(
            directory,
            manifest,
            directory / "reference.source"
            if manifest.get("reference") is not None
            else None,
        )
        result["execution_failures"] = [r for r in results if r["exit_code"] != 0]
        write_json(directory / "analysis.json", result)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "analyze"))
    parser.add_argument("manifest", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reference-file", type=Path)
    parser.add_argument("--lammps", default="lmp")
    parser.add_argument("--packmol", default="packmol")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    if args.mode == "run":
        result = run(
            manifest,
            args.directory,
            args.reference_file,
            lammps=args.lammps,
            packmol=args.packmol,
            workers=args.workers,
        )
    else:
        validate(manifest, args.reference_file)
        result = analyze(args.directory, manifest, args.reference_file)
        write_json(args.directory / "analysis.json", result)
    print(
        json.dumps(
            {
                "status": result["status"],
                "sampling_gate_passed": result["sampling_gate_passed"],
                "physical_validation": False,
            }
        )
    )
    if args.mode == "run" and result.get("execution_failures"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
