"""Fixed long-chain geometry panel and optional four-field native recipe smoke.

Each geometry case runs in a fresh process, with a wall-clock timeout and peak
RSS measurement. No geometry success is counted as force-field/MD qualification.
"""

import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path


def source_inventory(root):
    """Inventory executed package resources and this acceptance driver."""
    paths = [
        p
        for p in (root / "src/island").rglob("*")
        if p.is_file() and "__pycache__" not in p.parts
    ] + [root / "scripts/validate_j157.py"]
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(paths)
    }


def provenance():
    import importlib.metadata

    import island

    root = Path(__file__).resolve().parents[1]
    if Path(island.__file__).resolve() != root / "src/island/__init__.py":
        raise ValueError("Acceptance must import ISLAND from the driver source tree")
    packages = {}
    for name in ("numpy", "rdkit", "pytest", "scipy", "radonpy-pypi", "emc-pypi"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    return {
        "source_root": str(root),
        "source_files": source_inventory(root),
        "python": sys.version,
        "executable": sys.executable,
        "platform": platform.platform(),
        "packages": packages,
        "argv": sys.argv,
        "cwd": os.getcwd(),
        "environment": {
            name: os.environ.get(name)
            for name in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "PYTHONPATH",
                "OMPI_MCA_btl",
                "OMPI_MCA_pml",
                "UCX_TLS",
            )
        },
        "source_verified_after_run": False,
    }


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def recipe(kind, dp, seed=2026):
    polymers = {
        "PE": {"repeat_units": {"A": "*CC*"}, "dp": dp},
        "PEG": {"repeat_units": {"A": "*CCO*"}, "dp": dp},
        "PEEK": {
            "repeat_units": {"A": "*Oc1ccc(C(=O)c2ccc(Oc3ccc(*)cc3)cc2)cc1"},
            "dp": dp,
        },
        "block": {
            "repeat_units": {"A": "*CC*", "B": "*CCO*"},
            "blocks": [["A", dp // 2], ["B", dp - dp // 2]],
        },
        "comb": {
            "repeat_units": {"A": "*CC*"},
            "dp": dp,
            "branches": [
                {"anchor_repeat": i, "anchor_atom": 1, "psmiles": "*CCOCC"}
                for i in range(2, dp - 1, 10)
            ],
        },
        "star": {
            "repeat_units": {"A": "*CC*"},
            "dp": dp,
            "branches": [
                {
                    "anchor_repeat": dp // 2,
                    "anchor_atom": 1,
                    "psmiles": "*" + "CC" * (dp // 2),
                    "count": 2,
                }
            ],
        },
    }
    return {
        "architecture": kind if kind in ("block", "comb", "star") else "homopolymer",
        "polymer": {**polymers[kind], "end_groups": ["*C", "*C"]},
        "conformation": {"method": "graph_templates"},
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "seed": seed,
    }


def worker(payload, directory):
    import numpy as np
    import rdkit
    from rdkit import Chem

    from island.forcefields.assignment_core.topology import molecule, normalize
    from island.workflows.recipe_config import PolymerRecipe
    from island.workflows.recipe_conformation import generate

    result = {
        "status": "failed",
        "rdkit": rdkit.__version__,
        "python": platform.python_version(),
    }
    start = time.perf_counter()
    try:
        cfg = PolymerRecipe.from_dict(payload)
        graph = normalize(cfg.polymer_spec())
        assert not graph.blockers, graph.blockers
        mol = molecule(graph)
        result["graph_seconds"] = time.perf_counter() - start
        t = time.perf_counter()
        before = Chem.MolsToJSON([mol])
        integrity_seconds = time.perf_counter() - t
        t = time.perf_counter()
        output, record = generate(mol, cfg.conformation, cfg.seed)
        result["growth_seconds"] = time.perf_counter() - t
        xyz = output.GetConformer().GetPositions().copy()
        output.RemoveAllConformers()
        t = time.perf_counter()
        assert Chem.MolsToJSON([output]) == before == Chem.MolsToJSON([mol])
        result["graph_integrity_seconds"] = integrity_seconds + time.perf_counter() - t
        t = time.perf_counter()
        replay, repeated = generate(mol, cfg.conformation, cfg.seed)
        assert np.array_equal(xyz, replay.GetConformer().GetPositions())
        assert record["rollbacks"] == repeated["rollbacks"]
        result.update(
            status="passed",
            atoms=mol.GetNumAtoms(),
            replay_seconds=time.perf_counter() - t,
            exact_seed_replay=True,
            replay_scope="same_normalized_graph_fresh_templates_same_process",
            graph_preserved=True,
            coordinates_sha256=hashlib.sha256(xyz.tobytes()).hexdigest(),
            graph_sha256=hashlib.sha256(before.encode()).hexdigest(),
        )
        write(directory / "conformation.json", record)
        np.savez_compressed(directory / "coordinates.npz", xyz=xyz)
    except Exception as exc:  # noqa: BLE001 - retain all failed benchmark cases
        result.update(error_type=type(exc).__name__, error=str(exc))
    result.update(
        total_seconds=time.perf_counter() - start,
        peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    )
    write(directory / "result.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--worker", type=Path)
    parser.add_argument("--md", action="store_true")
    parser.add_argument(
        "--opls-model", help="Explicit OPLS model for a separate MD campaign"
    )
    parser.add_argument(
        "--kinds", nargs="+", choices=("PE", "PEG", "PEEK", "block", "comb", "star")
    )
    parser.add_argument("--lammps")
    parser.add_argument("--packmol")
    parser.add_argument("--timeout", type=int, default=300)
    args = parser.parse_args()
    if args.worker:
        worker(json.loads(args.worker.read_text()), args.output)
        return
    args.output.mkdir(parents=True, exist_ok=False)
    binding = provenance()
    write(args.output / "provenance.json", binding)
    if args.md:
        from island.workflows.recipe import digest, run_recipe

        assert args.lammps and args.packmol, "MD requires explicit engine paths"
        write(
            args.output / "engines.json",
            {
                key: {"path": str(Path(path).resolve()), "sha256": digest(Path(path))}
                for key, path in {
                    "lammps": args.lammps,
                    "packmol": args.packmol,
                }.items()
            },
        )
        rows = []
        for kind in args.kinds or ("PE", "block", "star", "comb"):
            for family in (
                ("opls",) if args.opls_model else ("gaff", "gaff2", "opls", "pcff")
            ):
                name = f"{kind}-{family}"
                payload = recipe(kind, 14 if kind == "comb" else 6, seed=173)
                payload.update(
                    chains=2,
                    density_g_cm3=0.15,
                    md={
                        "nvt_steps": 20,
                        "npt_steps": 20,
                        "production_steps": 20,
                        "sample_every": 10,
                        "segment_steps": 20,
                        "timestep_fs": 0.1,
                    },
                )
                payload["forcefield"] = {"name": family}
                if args.opls_model:
                    payload["forcefield"]["model"] = args.opls_model
                if family in ("gaff", "gaff2"):
                    payload["forcefield"]["charge"] = "gasteiger"
                write(args.output / f"{name}.json", payload)
                row = {"case": name, "status": "failed"}
                start = time.perf_counter()
                try:
                    engines = {"lammps": args.lammps, "packmol": args.packmol}
                    run_recipe(payload, args.output / name, stop_after="nvt", **engines)
                    result = run_recipe(payload, args.output / name, **engines)
                    assert result["status"] == "completed"
                    assert run_recipe(payload, args.output / name, **engines) == result
                    row.update(status="passed", resume=True, model=result["model"])
                except Exception as exc:  # noqa: BLE001 - retain backend failures
                    row.update(error_type=type(exc).__name__, error=str(exc))
                row["seconds"] = time.perf_counter() - start
                rows.append(row)
                write(args.output / "results.json", rows)
                print(json.dumps(row), flush=True)
    else:
        cases = [
            (kind, dp, seed)
            for kind in args.kinds or ("PE", "PEG", "PEEK", "block", "comb", "star")
            for dp in (100, 500, 1000)
            for seed in (2026, 2027)
        ]
        write(
            args.output / "plan.json",
            {
                "cases": cases,
                "timeout": args.timeout,
                "settings": "default GraphTemplateSettings",
                "physical_validation": "unmeasured",
                "rss": "fresh child process high water mark; includes imports and deterministic replay",
            },
        )
        rows = []
        for kind, dp, seed in cases:
            name = f"{kind}-dp{dp}-s{seed}"
            directory = args.output / name
            directory.mkdir()
            write(directory / "recipe.json", recipe(kind, dp, seed))
            try:
                with (directory / "worker.log").open("w") as log:
                    subprocess.run(
                        [
                            sys.executable,
                            __file__,
                            "--worker",
                            str(directory / "recipe.json"),
                            "--output",
                            str(directory),
                        ],
                        stdout=log,
                        stderr=log,
                        timeout=args.timeout,
                        check=True,
                        env=os.environ.copy(),
                    )
                row = json.loads((directory / "result.json").read_text())
            except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
                row = {
                    "status": "failed",
                    "error_type": type(exc).__name__,
                    "error": str(exc),
                }
                write(directory / "result.json", row)
            row.update(case=name)
            rows.append(row)
            write(args.output / "results.json", rows)
            print(json.dumps(row), flush=True)
    if source_inventory(Path(binding["source_root"])) != binding["source_files"]:
        raise ValueError("Acceptance source changed during execution")
    binding["source_verified_after_run"] = True
    write(args.output / "provenance.json", binding)
    if any(row["status"] != "passed" for row in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
