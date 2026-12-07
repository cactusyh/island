"""Reuse a verified J158 box and measure J159 compression and checkpoint recovery."""

import argparse
import json
import os
import threading
import time
from pathlib import Path
from unittest.mock import patch

import psutil

from island.conformations.periodic_geometry import audit_periodic_geometry
from island.workflows.recipe import digest, run_recipe, write_json
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_reuse import reuse_packing
from scripts.validate_j157 import provenance, source_inventory
from scripts.validate_j159 import protocol


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", required=True, type=Path)
    parser.add_argument("--packmol", required=True, type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = args.source.resolve()
    raw = json.loads((source / "recipe.json").read_text())
    reference = protocol("PE", 2026)
    raw.update(md=reference["md"], compression=reference["compression"])
    cfg = PolymerRecipe.from_dict(raw)
    engines = {k: getattr(args, k).resolve() for k in ("lammps", "packmol")}
    binding = provenance()
    driver = Path(__file__).resolve()
    manifest = {
        "source": str(source),
        "recipe": cfg.payload(),
        "provenance": binding,
        "driver_sha256": digest(driver),
        "source_packing_sha256": digest(source / "packing/checkpoint.json"),
        "engines": {
            k: {"path": str(v), "sha256": digest(v)} for k, v in engines.items()
        },
        "rss": "sum of controller and recursive live child RSS, sampled every 0.1 s; shared pages may be counted twice",
    }
    write_json(root / "manifest.json", manifest)
    record = {"status": "running", "stages": [], "audits": []}
    phase = "reuse"
    peaks = {}
    stop = threading.Event()
    process = psutil.Process(os.getpid())

    def monitor():
        while not stop.is_set():
            total = 0
            for child in [process, *process.children(recursive=True)]:
                try:
                    total += child.memory_info().rss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    pass
            peaks[phase] = max(peaks.get(phase, 0), total / 1024**2)
            stop.wait(0.1)

    def audited(*a, **kw):
        started = time.monotonic()
        result = audit_periodic_geometry(*a, **kw)
        record["audits"].append(
            {"phase": phase, "seconds": time.monotonic() - started, "result": result}
        )
        return result

    def step(name, action):
        nonlocal phase
        phase = name
        started = time.monotonic()
        try:
            return action()
        finally:
            record["stages"].append(
                {"stage": name, "seconds": time.monotonic() - started}
            )
            write_json(root / "results.json", record)
            print(name, record["stages"][-1]["seconds"], flush=True)

    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    out = root / "run"
    started = time.monotonic()
    try:
        with patch(
            "island.conformations.periodic_geometry.audit_periodic_geometry", audited
        ):
            step("reuse", lambda: reuse_packing(source, out, cfg))
            for name in ("assignment", "nvt"):
                step(
                    name,
                    lambda name=name: run_recipe(cfg, out, stop_after=name, **engines),
                )
            saved = None
            for index in range(1, len(cfg.compression.density_targets_g_cm3) + 1):
                name = f"compression-{index:04d}"
                result = step(
                    name,
                    lambda: run_recipe(cfg, out, stop_after="compression", **engines),
                )
                if result != {"status": "paused", "stage": name}:
                    raise ValueError(f"Unexpected pause: {result}")
                first = out / "compression-0001/checkpoint.json"
                saved = digest(first) if saved is None else saved
                if digest(first) != saved:
                    raise ValueError("First compression checkpoint changed")
            step("npt", lambda: run_recipe(cfg, out, stop_after="npt", **engines))
            before = {
                str(p.relative_to(out)): digest(p)
                for p in out.glob("*/checkpoint.json")
            }
            step("replay", lambda: run_recipe(cfg, out, stop_after="npt", **engines))
            after = {
                str(p.relative_to(out)): digest(p)
                for p in out.glob("*/checkpoint.json")
            }
            if before != after:
                raise ValueError("Completed replay changed checkpoints")
            if (
                digest(source / "packing/checkpoint.json")
                != manifest["source_packing_sha256"]
            ):
                raise ValueError("Source packing changed")
            record.update(
                status="passed",
                first_checkpoint_reused=True,
                completed_replay_unchanged=True,
                checkpoints=after,
            )
    except Exception as exc:  # noqa: BLE001 - retain failed experiments
        record.update(
            status="failed", error_type=type(exc).__name__, diagnostic=str(exc)
        )
    finally:
        stop.set()
        thread.join()
        record.update(
            seconds=time.monotonic() - started, peak_process_tree_rss_mib=peaks
        )
        write_json(root / "results.json", record)
    verified = (
        source_inventory(Path(binding["source_root"])) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and all(
            digest(v) == manifest["engines"][k]["sha256"] for k, v in engines.items()
        )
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
