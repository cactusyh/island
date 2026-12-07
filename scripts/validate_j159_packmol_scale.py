"""Replay archived 100,320-atom inputs with objective and process-tree monitoring."""

import argparse
import json
import os
import shutil
import signal
import threading
import time
from pathlib import Path

import numpy as np
import psutil
from rdkit import Chem

from island.conformations.periodic_geometry import audit_periodic_geometry
from island.epoxy.dynamics import invoke
from island.workflows.recipe import checkpoint, digest, write_json
from island.workflows.recipe_chains import expand
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_packing import assemble, verify_rigid_placement
from scripts.archive_j157 import verify_files
from scripts.packmol_progress import Progress
from scripts.validate_j157 import provenance, source_inventory


def load(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packmol", type=Path, required=True)
    parser.add_argument("--disable-movebad", action="store_true")
    parser.add_argument("--stagnant-loops", type=int, default=None)
    args = parser.parse_args()
    if args.stagnant_loops is not None and args.stagnant_loops < 1:
        parser.error("--stagnant-loops must be positive")
    source, root, engine = (
        args.source.resolve(),
        args.output.resolve(),
        args.packmol.resolve(),
    )
    root.mkdir(parents=True, exist_ok=False)
    binding = provenance()
    repo = Path(binding["source_root"])
    archived = load(repo / "docs/evidence/phase_4j158_closeout/archive-manifest.json")[
        "scale-100320-raw.tar.gz"
    ]["members"]
    verify_files(source, archived)
    (previous,) = source.glob("failed-packing-*/attempt-000")
    raw = load(source / "recipe.json")
    raw["packing"]["packmol_timeout_seconds"] = None
    raw["packing"]["packmol_disable_movebad"] = args.disable_movebad
    cfg = PolymerRecipe.from_dict(raw)
    run = root / "run"
    run.mkdir()
    write_json(run / "recipe.json", cfg.payload())
    driver = Path(__file__).resolve()
    helper = driver.with_name("packmol_progress.py")
    manifest = {
        "source": str(source),
        "source_files": archived,
        "provenance": binding,
        "driver_sha256": digest(driver),
        "helper_sha256": digest(helper),
        "engine": {"path": str(engine), "sha256": digest(engine)},
        "timeout_seconds": None,
        "disable_movebad": args.disable_movebad,
        "stagnant_loops": args.stagnant_loops,
        "improvement_relative_threshold": 1e-6,
        "poll_seconds": 1,
        "rss_scope": "controller and recursive live children; shared pages may be counted twice",
        "gfortran_unbuffered_all": "y",
    }
    write_json(root / "manifest.json", manifest)
    result = {"status": "failed"}
    started = time.monotonic()
    progress = Progress()
    stop = threading.Event()
    engine_done = threading.Event()
    reason = {}
    peaks = {"process_tree_rss_mib": 0.0}
    process = psutil.Process()

    def observe(path):
        position = 0
        with (
            (root / "resources.jsonl").open("w") as resources,
            (root / "progress.jsonl").open("w") as observations,
        ):
            while not stop.is_set():
                seconds = time.monotonic() - started
                rss = 0
                for child in [process, *process.children(recursive=True)]:
                    try:
                        rss += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                mib = rss / 1024**2
                peaks["process_tree_rss_mib"] = max(peaks["process_tree_rss_mib"], mib)
                resources.write(
                    json.dumps({"seconds": seconds, "process_tree_rss_mib": mib}) + "\n"
                )
                resources.flush()
                if path.exists():
                    with path.open() as stream:
                        stream.seek(position)
                        rows = progress.feed(stream.read())
                        position = stream.tell()
                    for row in rows:
                        observations.write(
                            json.dumps({"seconds": seconds, **row}) + "\n"
                        )
                    observations.flush()
                    if rows:
                        write_json(
                            root / "progress.json", {"seconds": seconds, **rows[-1]}
                        )
                    if (
                        not engine_done.is_set()
                        and args.stagnant_loops
                        and progress.stagnant >= args.stagnant_loops
                    ):
                        reason["stop"] = "objective_stagnation"
                        os.kill(os.getpid(), signal.SIGINT)
                        return
                stop.wait(1)

    def monitor(path):
        try:
            observe(path)
        except Exception as exc:  # noqa: BLE001 - never silently lose monitoring
            reason.update(stop="monitor_error", diagnostic=str(exc))
            os.kill(os.getpid(), signal.SIGINT)

    thread = None
    native_start = None
    try:
        with checkpoint(run, "packing") as (work, _):
            trial = work / "attempt-000"
            trial.mkdir()
            for path in previous.iterdir():
                if path.is_dir() and path.name.startswith("chain-"):
                    shutil.copytree(path, trial / path.name)
                elif path.name in ("chains.json", "pack.in") or path.match(
                    "monomer*.xyz"
                ):
                    shutil.copyfile(path, trial / path.name)
            if args.disable_movebad:
                (trial / "pack.in").write_text(
                    "disable_movebad\n" + (trial / "pack.in").read_text()
                )
            write_json(
                work / "replay-source.json",
                {
                    "manifest_sha256": digest(root / "manifest.json"),
                    "original_pack_in_sha256": digest(previous / "pack.in"),
                    "actual_pack_in_sha256": digest(trial / "pack.in"),
                    "disable_movebad": args.disable_movebad,
                },
            )
            os.environ["GFORTRAN_UNBUFFERED_ALL"] = "y"
            thread = threading.Thread(
                target=monitor, args=(trial / "pack.log",), daemon=True
            )
            thread.start()
            native_start = time.monotonic()
            with (trial / "pack.in").open() as inp:
                invoke(
                    str(engine), [], trial, "pack.log", inp, timeout=None, isolate=True
                )
            engine_done.set()
            result["packmol_seconds"] = time.monotonic() - native_start
            if "Success!" not in (trial / "pack.log").read_text():
                raise ValueError("PACKMOL did not report successful packing")
            chains, symbols = [], []
            for i in range(cfg.chains):
                entry = load(trial / f"chain-{i + 1:05d}/chain.json")
                if entry["blockers"]:
                    raise ValueError("Source graph has blockers")
                (mol,) = Chem.JSONToMols(entry["molecule_json"])
                xyz = Chem.MolFromXYZBlock((trial / f"monomer{i}.xyz").read_text())
                if [a.GetSymbol() for a in xyz.GetAtoms()] != [
                    a.GetSymbol() for a in mol.GetAtoms()
                ]:
                    raise ValueError("Source XYZ and graph atom order differ")
                mol.AddConformer(Chem.Conformer(xyz.GetConformer()))
                chains.append(mol)
                symbols.extend(a.GetSymbol() for a in mol.GetAtoms())
            lines = (trial / "packed.xyz").read_text().splitlines()
            rows = [line.split() for line in lines[2:]]
            if int(lines[0]) != len(symbols) or [r[0] for r in rows] != symbols:
                raise ValueError("Packed atom inventory/order changed")
            xyz = np.array([r[1:4] for r in rows], dtype=float)
            pbc = next(
                line.split()[1:]
                for line in (trial / "pack.in").read_text().splitlines()
                if line.startswith("pbc ")
            )
            box = np.array(pbc, dtype=float)
            mol, site_map = assemble(chains, expand(cfg))
            audit_start = time.monotonic()
            audit = audit_periodic_geometry(
                mol,
                xyz,
                box,
                site_map=site_map,
                expected_density=cfg.density_g_cm3,
                vdw_scale=cfg.packing.vdw_scale,
                max_reported_contacts=cfg.packing.max_reported_contacts,
            )
            residual = verify_rigid_placement(chains, xyz)
            audit["rigid_placement_max_error_A"] = residual
            audit["rigid_placement_tolerance_A"] = 1e-5
            if residual > 1e-5:
                audit["status"] = "failed"
                audit["reasons"].append("nonrigid_placement")
            write_json(work / "periodic-geometry.json", audit)
            result.update(audit=audit, audit_seconds=time.monotonic() - audit_start)
            if audit["status"] != "passed":
                raise ValueError("Packed geometry failed independent audit")
            (work / "molecule.json").write_text(Chem.MolsToJSON([mol]))
            np.savez(work / "coordinates.npz", xyz=xyz, box=box)
            write_json(work / "site-map.json", site_map)
            for name in (
                "chains.json",
                "pack.in",
                "pack.log",
                "packed.xyz",
                "monomer0.xyz",
            ):
                shutil.copyfile(trial / name, work / name)
            shutil.copyfile(trial / "chain-00001/chain.json", work / "chain.json")
            write_json(
                work / "packing-attempts.json",
                [
                    {
                        "directory": "attempt-000",
                        "status": "completed",
                        "replayed_archived_input": True,
                    }
                ],
            )
        result.update(
            status="passed", checkpoint_sha256=digest(run / "packing/checkpoint.json")
        )
    except (Exception, KeyboardInterrupt) as exc:  # noqa: BLE001 - retain failures
        result.update(
            status=reason.get("stop", "failed"),
            error_type=type(exc).__name__,
            diagnostic=str(exc),
        )
    finally:
        if native_start is not None:
            result.setdefault("packmol_seconds", time.monotonic() - native_start)
        stop.set()
        if thread:
            thread.join()
        result.update(
            seconds=time.monotonic() - started,
            peak_rss=peaks,
            completed_loops=progress.completed,
            best_observed_objective=progress.best,
            monitor=reason,
        )
        write_json(root / "results.json", result)
    verify_files(source, archived)
    verified = (
        source_inventory(repo) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and digest(helper) == manifest["helper_sha256"]
        and digest(engine) == manifest["engine"]["sha256"]
    )
    write_json(
        root / "receipt.json",
        {
            "source_verified_after_run": verified,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
        },
    )
    print(result["status"], result.get("diagnostic", ""), flush=True)
    if result["status"] != "passed" or not verified:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
