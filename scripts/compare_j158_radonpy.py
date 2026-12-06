"""Compare linear chain builders under the same periodic packing contract."""

import argparse
import importlib.metadata
import itertools
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import partial
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from island.conformations.graph_templates import validate_geometry
from island.forcefields.assignment_core.topology import molecule, normalize
from island.workflows.recipe import _build_chain, checkpoint, digest, write_json
from island.workflows.recipe_chains import pack_chains
from island.workflows.recipe_config import PolymerRecipe
from scripts.validate_j157 import provenance, recipe
from scripts.validate_j158 import load

METHODS = ("graph_templates", "radonpy_rw", "radonpy_rw_mmff")
KINDS = ("PE", "PEG", "block", "PEEK")


def canonical(mol):
    return Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)


def embed_linked_template(psmiles, seed):
    mol = Chem.AddHs(Chem.MolFromSmiles(psmiles.replace("*", "[3H]")))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError("RadonPy template embedding failed")
    return mol


def radon_chain(kind, dp, seed, method):
    from radonpy.core import const, poly

    const.tqdm_disable = True
    random.seed(seed)
    np.random.seed(seed)
    opt = "rdkit" if method == "radonpy_rw_mmff" else None
    polymer = recipe(kind, dp)["polymer"]
    repeats = polymer["repeat_units"]
    if "blocks" in polymer:
        chain = poly.block_copolymerize_rw(
            [
                embed_linked_template(repeats[label], seed + i)
                for i, (label, _) in enumerate(polymer["blocks"])
            ],
            [count for _, count in polymer["blocks"]],
            tacticity="isotactic",
            opt=opt,
        )
    else:
        chain = poly.polymerize_rw(
            embed_linked_template(repeats["A"], seed),
            dp,
            tacticity="isotactic",
            opt=opt,
        )
    return poly.terminate_rw(chain, embed_linked_template("*C", seed + 2), opt=opt)


def compare_chain(
    case, identity, cfg, directory, *, random_coordinates, conformer_seed
):
    started = time.monotonic()
    method = case["method"]
    if method == "graph_templates":
        mol = _build_chain(
            cfg,
            directory,
            random_coordinates=random_coordinates,
            conformer_seed=conformer_seed,
        )
    else:
        mol = radon_chain(case["kind"], case["dp"], conformer_seed, method)
    seconds = time.monotonic() - started
    smiles = canonical(mol)
    if (mol.GetNumAtoms(), smiles) != identity:
        raise ValueError("Generated molecule differs from the specified capped polymer")
    xyz = mol.GetConformer().GetPositions()
    if xyz.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(xyz).all():
        raise ValueError("Generated molecule lacks finite coordinates")
    try:
        geometry = {"status": "passed", **validate_geometry(mol, xyz, 0.6)}
    except ValueError as exc:
        # Preserve native overlaps as measured observations. A successful box
        # must still pass the common final geometry gate in pack_chains.
        geometry = {"status": "failed", "error": str(exc)}
    write_json(
        directory / "chain-metrics.json",
        {
            "atoms": mol.GetNumAtoms(),
            "seed": conformer_seed,
            "method": method,
            "seconds": seconds,
            "graph_matches_recipe": True,
            "coordinate_span_A": np.ptp(xyz, axis=0).tolist(),
            "geometry": geometry,
        },
    )
    if method != "graph_templates":
        write_json(
            directory / "chain.json",
            {"smiles": smiles, "atoms": mol.GetNumAtoms(), "method": method},
        )
    return mol


def worker(work):
    case = load(work / "case.json")
    manifest = load(work.parent / "manifest.json")
    payload = recipe(case["kind"], case["dp"], case["seed"])
    payload.update(
        chains=2, density_g_cm3=case["density_g_cm3"], packing=manifest["packing"]
    )
    write_json(work / "recipe.json", payload)
    started = time.monotonic()
    row = {**case, "status": "failed"}
    try:
        cfg = PolymerRecipe.from_dict(payload)
        target = molecule(normalize(cfg.polymer_spec()))
        identity = target.GetNumAtoms(), canonical(target)
        with checkpoint(work, "packing") as (stage, exists):
            if not exists:
                pack_chains(
                    cfg,
                    stage,
                    manifest["packmol"]["path"],
                    chain_builder=partial(compare_chain, case, identity),
                )
        stage = work / "packing"
        row.update(status="passed", geometry=load(stage / "periodic-geometry.json"))
    except Exception as exc:  # noqa: BLE001 - preserve upstream diagnostics
        row.update(error_type=type(exc).__name__, error=str(exc))
        stage = next(iter(work.glob("failed-packing-*")), work)
    attempts = stage / "packing-attempts.json"
    if attempts.exists():
        row["attempts"] = load(attempts)
        if row["status"] != "passed":
            row["category"] = row["attempts"][-1]["category"]
    row["chain_metrics"] = [
        {"path": str(path.relative_to(stage)), **load(path)}
        for path in sorted(stage.glob("attempt-*/chain-*/chain-metrics.json"))
    ]
    row["seconds"] = time.monotonic() - started
    write_json(work / "result.json", row)


def run_case(output, case, timeout):
    import psutil

    work = output / case["id"]
    work.mkdir()
    write_json(work / "case.json", case)
    started = time.monotonic()
    with (work / "worker.log").open("w") as stream:
        child = subprocess.Popen(
            [sys.executable, str(Path(__file__).resolve()), "--worker", str(work)],
            stdout=stream,
            stderr=subprocess.STDOUT,
        )
        try:
            code = child.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            try:
                descendants = psutil.Process(child.pid).children(recursive=True)
            except psutil.NoSuchProcess:
                descendants = []
            for descendant in reversed(descendants):
                try:
                    descendant.kill()
                except psutil.NoSuchProcess:
                    pass
            child.kill()
            child.wait()
            code = None
    result = work / "result.json"
    if code == 0 and result.exists():
        return load(result)
    row = {
        **case,
        "status": "failed",
        "category": "case_timeout" if code is None else "worker_exit",
        "seconds": time.monotonic() - started,
        "returncode": code,
    }
    row["chain_metrics"] = [
        {"path": str(path.relative_to(work)), **load(path)}
        for path in sorted(work.rglob("chain-metrics.json"))
    ]
    write_json(result, row)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--packmol", type=Path)
    parser.add_argument("--dp", type=int, default=100)
    parser.add_argument(
        "--kinds", nargs="+", choices=KINDS, default=["PE", "PEG", "block"]
    )
    parser.add_argument("--seeds", nargs="+", type=int, default=[2026, 2027])
    parser.add_argument("--density", nargs="+", type=float, default=[0.15, 0.6])
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--case-timeout", type=float, default=480)
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker is not None:
        worker(args.worker)
        return
    if (
        args.output is None
        or args.packmol is None
        or args.jobs < 1
        or args.dp < 2
        or not np.isfinite(args.case_timeout)
        or args.case_timeout <= 0
        or any(not np.isfinite(d) or d <= 0 for d in args.density)
        or any(not 1 <= s <= 900_000_000 for s in args.seeds)
    ):
        parser.error("Supply an output path, PACKMOL path and valid case settings")
    if importlib.metadata.version("radonpy-pypi") != "0.2.11":
        parser.error("This comparison pins RadonPy 0.2.11")
    from radonpy.core import poly

    executable = args.packmol.resolve()
    if not executable.is_file() or not os.access(executable, os.X_OK):
        parser.error("PACKMOL path must be executable")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    settings = {
        "max_attempts": 4,
        "packmol_timeout_seconds": 600,
        "vdw_scale": 0.6,
        "max_reported_contacts": 100,
    }
    cases = [
        {
            "id": f"{k}-dp{args.dp}-d{d:g}-s{s}-{m}",
            "kind": k,
            "dp": args.dp,
            "density_g_cm3": d,
            "seed": s,
            "method": m,
        }
        for d, k, s, m in itertools.product(
            dict.fromkeys(args.density),
            dict.fromkeys(args.kinds),
            dict.fromkeys(args.seeds),
            dict.fromkeys(args.methods),
        )
    ]
    binding = provenance()
    script = Path(__file__).resolve()
    driver_sha256 = digest(script)
    write_json(
        output / "manifest.json",
        {
            "schema": "island.j158.radonpy_comparison.v1",
            "cases": cases,
            "packing": settings,
            "case_timeout_seconds": args.case_timeout,
            "workers": args.jobs,
            "packmol": {"path": str(executable), "sha256": digest(executable)},
            "radonpy_poly_sha256": digest(Path(poly.__file__)),
            "driver_sha256": driver_sha256,
            "provenance": binding,
        },
    )
    rows = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [
            pool.submit(run_case, output, case, args.case_timeout) for case in cases
        ]
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            write_json(
                output / "results.json", sorted(rows, key=lambda item: item["id"])
            )
            print(row["id"], row["status"], row.get("category", ""), flush=True)
    final = provenance()
    if (
        final["source_files"] != binding["source_files"]
        or digest(script) != driver_sha256
    ):
        raise ValueError("Comparison sources changed during execution")
    write_json(
        output / "receipt.json",
        {
            "cases": len(rows),
            "passed": sum(row["status"] == "passed" for row in rows),
            "manifest_sha256": digest(output / "manifest.json"),
            "results_sha256": digest(output / "results.json"),
            "source_verified_after_run": True,
        },
    )


if __name__ == "__main__":
    main()
