"""Fixed-input CG/SD, step-limit, PPPM and budget sensitivity; no MD or packing."""

import argparse
import fcntl
import json
import shutil
from dataclasses import asdict
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.conformations.periodic_geometry import audit_periodic_geometry
from island.epoxy.dynamics import last_frame
from island.workflows.recipe import checkpoint, digest, write_json
from island.workflows.recipe_compression import site_order
from island.workflows.recipe_minimization import run_minimization
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import provenance, source_inventory


def cases():
    base = {
        "style": "cg",
        "dmax_A": 0.08,
        "energy_tolerance": 0,
        "force_tolerance_kcal_mol_A": 0.1,
        "max_iterations": 5000,
        "max_evaluations": 20000,
        "require_force_convergence": False,
    }
    variants = {
        "cg_baseline": ({}, 1e-5),
        "sd": ({"style": "sd"}, 1e-5),
        "cg_dmax002": ({"dmax_A": 0.02}, 1e-5),
        "cg_pppm6": ({}, 1e-6),
        "cg_pppm7": ({}, 1e-7),
        "cg_budget": ({"max_iterations": 20000, "max_evaluations": 80000}, 1e-5),
    }
    result = {}
    for sample in ("small2026", "small2027", "scale10944"):
        for name, (changes, accuracy) in variants.items():
            if sample == "scale10944" and name in ("cg_pppm6", "cg_budget"):
                continue
            result[f"{sample}-{name}"] = {
                "sample": sample,
                "settings": asdict(RecipeMinimization(**{**base, **changes})),
                "kspace_accuracy": accuracy,
                "threads": 2,
            }
    return result


def snapshot(source, parent, name):
    # Preserve model and atom mapping; no parameter assignment or packing calls.
    for stage in ("assignment", "field", "packing"):
        verify_files(
            source / stage, json.loads((source / stage / "checkpoint.json").read_text())
        )
    with checkpoint(parent, name) as (work, exists):
        if exists:
            raise FileExistsError("Input snapshot already exists")
        for stage in ("assignment", "field"):
            shutil.copytree(source / stage, work / stage)
        (work / "packing").mkdir()
        for file in (
            "molecule.json",
            "site-map.json",
            "coordinates.npz",
            "periodic-geometry.json",
        ):
            shutil.copyfile(source / "packing" / file, work / "packing" / file)
        shutil.copyfile(source / "recipe.json", work / "recipe.json")
        shutil.copyfile(
            source / "nvt/minimization.json", work / "historical-minimization.json"
        )
        shutil.copyfile(
            source / "nvt/minimized.dump", work / "historical-minimized.dump"
        )
        write_json(
            work / "origin.json",
            {
                "source": str(source),
                "checkpoints": {
                    stage: digest(source / stage / "checkpoint.json")
                    for stage in ("assignment", "field", "packing")
                },
            },
        )


def audit(source, native, box):
    (mol,) = Chem.JSONToMols((source / "packing/molecule.json").read_text())
    mapping = json.loads((source / "assignment/assignment.json").read_text())[
        "site_groups"
    ]
    order = site_order(mapping, mol.GetNumAtoms())
    xyz = np.empty_like(native)
    xyz[order] = native
    recipe = json.loads((source / "recipe.json").read_text())
    return audit_periodic_geometry(
        mol,
        xyz,
        box,
        site_map=json.loads((source / "packing/site-map.json").read_text()),
        coordinate_mode="wrapped",
        expected_density=recipe["density_g_cm3"],
        vdw_scale=recipe["packing"]["vdw_scale"],
    )


def run(root, engine):
    manifest = json.loads((root / "manifest.json").read_text())
    if (
        manifest["cases"] != cases()
        or digest(Path(engine)) != manifest["engine"]["sha256"]
    ):
        raise ValueError("Campaign configuration or engine changed")
    repo = Path(__file__).resolve().parents[1]
    verify_files(repo, manifest["provenance"]["source_files"])
    verify_files(repo, manifest["helper_sha256"])
    if digest(Path(__file__)) != manifest["driver_sha256"]:
        raise ValueError("Campaign driver changed")
    for name in manifest["sources"]:
        with checkpoint(root / "inputs", name):
            pass
    rows = []
    for name, cfg in manifest["cases"].items():
        source = root / "inputs" / cfg["sample"]
        out = root / "run" / name
        row = {"case": name, **cfg}
        try:
            result = run_minimization(
                source / "assignment",
                out,
                RecipeMinimization(**cfg["settings"]),
                lammps=engine,
                kspace_accuracy=cfg["kspace_accuracy"],
                threads=cfg["threads"],
            )
            with checkpoint(out, "audit") as (work, exists):
                if not exists:
                    _, xyz0, box0, _, _ = last_frame(out / "minimization/initial.dump")
                    _, xyz, box, _, _ = last_frame(out / "minimization/minimized.dump")
                    initial = audit(source, xyz0, box0)
                    final = audit(source, xyz, box)
                    write_json(work / "initial-geometry.json", initial)
                    write_json(work / "periodic-geometry.json", final)
                    write_json(
                        work / "parent.json",
                        {
                            "minimization_sha256": digest(
                                out / "minimization/checkpoint.json"
                            )
                        },
                    )
                else:
                    initial = json.loads((work / "initial-geometry.json").read_text())
                    final = json.loads((work / "periodic-geometry.json").read_text())
            if json.loads((out / "audit/parent.json").read_text())[
                "minimization_sha256"
            ] != digest(out / "minimization/checkpoint.json"):
                raise ValueError("Geometry audit parent changed")
            row.update(
                status="completed",
                result=result,
                initial_geometry=initial["status"],
                final_geometry=final["status"],
                checkpoint_sha256=digest(out / "minimization/checkpoint.json"),
            )
        except Exception as exc:  # noqa: BLE001 - preserve the fixed denominator
            row.update(
                status="engine_or_audit_error",
                error_type=type(exc).__name__,
                error=str(exc),
            )
        rows.append(row)
        write_json(root / "results.json", rows)
        report = row.get("result", {}).get("minimization", {})
        print(
            name,
            row["status"],
            report.get("stopping_criterion"),
            report.get("system_force_two_norm_kcal_mol_A"),
            flush=True,
        )
    for name in manifest["sources"]:
        with checkpoint(root / "inputs", name):
            pass
    verified = (
        source_inventory(repo) == manifest["provenance"]["source_files"]
        and digest(Path(__file__)) == manifest["driver_sha256"]
        and all(digest(repo / n) == sha for n, sha in manifest["helper_sha256"].items())
        and digest(Path(engine)) == manifest["engine"]["sha256"]
    )
    write_json(
        root / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
        },
    )
    if not verified or any(r["status"] != "completed" for r in rows):
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    for name in ("small2026", "small2027", "scale10944"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=True)
    engine = shutil.which(args.lammps)
    if engine is None:
        raise FileNotFoundError(args.lammps)
    engine = str(Path(engine).resolve())
    with (root / ".campaign.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if not (root / "manifest.json").exists():
            if any(p.name != ".campaign.lock" for p in root.iterdir()):
                raise FileExistsError("New campaign requires an empty directory")
            sources = {
                name: getattr(args, name)
                for name in ("small2026", "small2027", "scale10944")
            }
            if not all(sources.values()):
                raise ValueError(
                    "All three source directories are required for a new campaign"
                )
            (root / "inputs").mkdir()
            for name, source in sources.items():
                snapshot(source.resolve(), root / "inputs", name)
            driver = Path(__file__).resolve()
            write_json(
                root / "manifest.json",
                {
                    "schema": "island.minimization-sensitivity.v1",
                    "sources": list(sources),
                    "cases": cases(),
                    "provenance": provenance(),
                    "driver_sha256": digest(driver),
                    "helper_sha256": {
                        "scripts/archive_j157.py": digest(
                            driver.with_name("archive_j157.py")
                        )
                    },
                    "engine": {"path": engine, "sha256": digest(Path(engine))},
                    "scope": "fixed-assignment minimization diagnostics; no MD or equilibrium claim",
                },
            )
        run(root, engine)


if __name__ == "__main__":
    main()
