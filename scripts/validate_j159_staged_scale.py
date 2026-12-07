"""Experimental fixed-prefix PACKMOL placement on the archived PE scale inputs."""

import argparse
import json
import os
import shutil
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
from scripts.validate_j157 import provenance, source_inventory


def load(path):
    return json.loads(path.read_text())


def xyz_text(symbols, xyz):
    return (
        str(len(xyz))
        + "\n\n"
        + "".join(
            f"{s} {x:.12f} {y:.12f} {z:.12f}\n"
            for s, (x, y, z) in zip(symbols, xyz, strict=True)
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packmol", required=True, type=Path)
    parser.add_argument("--batch-chains", type=int, default=15)
    parser.add_argument("--loops-per-batch", type=int, default=100)
    parser.add_argument("--boundary-margin", type=float, default=0.2)
    args = parser.parse_args()
    if min(args.batch_chains, args.loops_per_batch) < 1:
        parser.error("batch and loop counts must be positive")
    if not np.isfinite(args.boundary_margin) or args.boundary_margin < 0:
        parser.error("boundary margin must be finite and nonnegative")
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
    cfg = PolymerRecipe.from_dict(raw)
    driver = Path(__file__).resolve()
    manifest = {
        "method": "experimental_fixed_prefix_batches",
        "batch_chains": args.batch_chains,
        "loops_per_batch": args.loops_per_batch,
        "boundary_margin_A": args.boundary_margin,
        "timeout_seconds": None,
        "provenance": binding,
        "source": str(source),
        "source_files": archived,
        "driver_sha256": digest(driver),
        "engine": {"path": str(engine), "sha256": digest(engine)},
    }
    write_json(root / "manifest.json", manifest)
    run = root / "run"
    run.mkdir()
    write_json(run / "recipe.json", cfg.payload())
    stages = root / "stages"
    stages.mkdir()
    record = {"status": "running", "stages": []}
    phase = "load"
    peak = {}
    stop = threading.Event()
    process = psutil.Process()
    start = time.monotonic()

    def monitor():
        with (root / "resources.jsonl").open("w") as stream:
            while not stop.is_set():
                total = 0
                for p in [process, *process.children(recursive=True)]:
                    try:
                        total += p.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                mib = total / 1024**2
                peak[phase] = max(peak.get(phase, 0), mib)
                stream.write(
                    json.dumps(
                        {
                            "seconds": time.monotonic() - start,
                            "stage": phase,
                            "process_tree_rss_mib": mib,
                        }
                    )
                    + "\n"
                )
                stream.flush()
                stop.wait(1)

    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    try:
        chains, symbols = [], []
        for i in range(cfg.chains):
            data = load(previous / f"chain-{i + 1:05d}/chain.json")
            if data["blockers"]:
                raise ValueError("Source graph blocked")
            (mol,) = Chem.JSONToMols(data["molecule_json"])
            placed = Chem.MolFromXYZBlock((previous / f"monomer{i}.xyz").read_text())
            ss = [a.GetSymbol() for a in mol.GetAtoms()]
            if ss != [a.GetSymbol() for a in placed.GetAtoms()]:
                raise ValueError("Source XYZ and graph order differs")
            mol.AddConformer(Chem.Conformer(placed.GetConformer()))
            chains.append(mol)
            symbols.extend(ss)
        lengths = np.cumsum([0] + [m.GetNumAtoms() for m in chains])
        pbc = next(
            line.split()[1:]
            for line in (previous / "pack.in").read_text().splitlines()
            if line.startswith("pbc ")
        )
        box = np.array(pbc, float)
        margin = args.boundary_margin
        if np.any(box <= 2 * margin):
            raise ValueError("Boundary margin consumes the packing region")
        masses = np.array([sum(a.GetMass() for a in m.GetAtoms()) for m in chains])
        recipes = expand(cfg)
        xyz = np.empty((0, 3))
        parent = None
        os.environ["GFORTRAN_UNBUFFERED_ALL"] = "y"
        for batch, first in enumerate(range(0, cfg.chains, args.batch_chains), 1):
            end = min(first + args.batch_chains, cfg.chains)
            phase = f"batch-{batch:04d}"
            begun = time.monotonic()
            with checkpoint(stages, phase) as (work, _):
                contract = {
                    "first_chain": first + 1,
                    "last_chain": end,
                    "parent_checkpoint_sha256": parent,
                    "seed": cfg.seed + batch - 1,
                }
                write_json(work / "stage.json", contract)
                script = (
                    f"filetype xyz\ntolerance 1.9\nseed {cfg.seed + batch - 1}\nnloop {args.loops_per_batch}\noutput packed.xyz\npbc "
                    + " ".join(pbc)
                    + "\n"
                )
                if first:
                    (work / "prefix.xyz").write_text(xyz_text(symbols[: len(xyz)], xyz))
                    script += "structure prefix.xyz\n number 1\n fixed 0 0 0 0 0 0\nend structure\n"
                for i in range(first, end):
                    name = f"monomer{i}.xyz"
                    shutil.copyfile(previous / name, work / name)
                    script += (
                        f"structure {name}\n number 1\n inside box {margin} {margin} {margin} "
                        + " ".join(str(v - margin) for v in box)
                        + "\nend structure\n"
                    )
                (work / "pack.in").write_text(script)
                with (work / "pack.in").open() as inp:
                    invoke(
                        str(engine),
                        [],
                        work,
                        "pack.log",
                        inp,
                        timeout=None,
                        isolate=True,
                    )
                native_seconds = time.monotonic() - begun
                if "Success!" not in (work / "pack.log").read_text():
                    raise ValueError(
                        "Batch exhausted native iterations without successful packing"
                    )
                lines = (work / "packed.xyz").read_text().splitlines()
                rows = [line.split() for line in lines[2:]]
                if (
                    int(lines[0]) != lengths[end]
                    or [r[0] for r in rows] != symbols[: lengths[end]]
                ):
                    raise ValueError("Batch output changed atom ordering")
                current = np.array([r[1:4] for r in rows], float)
                if not np.allclose(current[: len(xyz)], xyz, rtol=0, atol=1e-6):
                    raise ValueError("PACKMOL changed the fixed prefix coordinates")
                mol, site_map = assemble(chains[:end], recipes[:end])
                audit_start = time.monotonic()
                audit = audit_periodic_geometry(
                    mol,
                    current,
                    box,
                    site_map=site_map,
                    expected_density=float(
                        cfg.density_g_cm3 * masses[:end].sum() / masses.sum()
                    ),
                    vdw_scale=cfg.packing.vdw_scale,
                    max_reported_contacts=cfg.packing.max_reported_contacts,
                )
                residual = verify_rigid_placement(chains[:end], current)
                audit["rigid_placement_max_error_A"] = residual
                audit["rigid_placement_tolerance_A"] = 1e-5
                if residual > 1e-5:
                    audit["status"] = "failed"
                    audit["reasons"].append("nonrigid_placement")
                write_json(work / "periodic-geometry.json", audit)
                if audit["status"] != "passed":
                    raise ValueError("Batch failed independent periodic audit")
                row = {
                    **contract,
                    "stage": phase,
                    "status": "passed",
                    "packmol_seconds": native_seconds,
                    "audit_seconds": time.monotonic() - audit_start,
                    "atoms": int(lengths[end]),
                    "density_g_cm3": audit["density_g_cm3"],
                }
                write_json(work / "result.json", row)
            xyz = current
            parent = digest(stages / phase / "checkpoint.json")
            record["stages"].append(row)
            write_json(root / "results.json", record)
            print(phase, end, "passed", round(time.monotonic() - begun, 2), flush=True)
        phase = "commit"
        with checkpoint(run, "packing") as (work, _):
            shutil.copytree(stages, work / "stages")
            shutil.copytree(previous, work / "original-failed-input")
            shutil.copyfile(root / "manifest.json", work / "staged-provenance.json")
            (work / "molecule.json").write_text(Chem.MolsToJSON([mol]))
            np.savez(work / "coordinates.npz", xyz=xyz, box=box)
            write_json(work / "site-map.json", site_map)
            write_json(work / "periodic-geometry.json", audit)
            (work / "packed.xyz").write_text(xyz_text(symbols, xyz))
            shutil.copyfile(previous / "chains.json", work / "chains.json")
            shutil.copyfile(previous / "chain-00001/chain.json", work / "chain.json")
            write_json(work / "packing-attempts.json", record["stages"])
        record.update(
            status="passed", checkpoint_sha256=digest(run / "packing/checkpoint.json")
        )
    except (Exception, KeyboardInterrupt) as exc:  # noqa: BLE001 - preserve every stage
        record.update(
            status="failed",
            failed_stage=phase,
            error_type=type(exc).__name__,
            diagnostic=str(exc),
        )
    finally:
        stop.set()
        thread.join()
        record.update(seconds=time.monotonic() - start, peak_process_tree_rss_mib=peak)
        write_json(root / "results.json", record)
    verify_files(source, archived)
    verified = (
        source_inventory(repo) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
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
    print(record["status"], record.get("diagnostic", ""), flush=True)
    if not verified or record["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
