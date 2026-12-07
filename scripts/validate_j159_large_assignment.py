"""Verify an audited large packing through assignment, native run 0 and replay."""

import argparse
import json
import threading
import time
from pathlib import Path

import numpy as np
import psutil

from island.workflows.recipe import digest, run_recipe, write_json
from island.workflows.recipe_compression import site_order
from island.workflows.recipe_reuse import reuse_packing
from scripts.validate_j157 import provenance, source_inventory
from scripts.validate_j159_topology import evaluate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packmol", required=True, type=Path)
    parser.add_argument("--lammps", required=True, type=Path)
    args = parser.parse_args()
    source, root = args.source.resolve(), args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    raw = json.loads((source / "recipe.json").read_text())
    engines = {k: getattr(args, k).resolve() for k in ("packmol", "lammps")}
    binding = provenance()
    driver = Path(__file__).resolve()
    helper = driver.with_name("validate_j159_topology.py")
    manifest = {
        "provenance": binding,
        "source": str(source),
        "driver_sha256": digest(driver),
        "helper_sha256": digest(helper),
        "source_packing_sha256": digest(source / "packing/checkpoint.json"),
        "engines": {
            k: {"path": str(v), "sha256": digest(v)} for k, v in engines.items()
        },
    }
    write_json(root / "manifest.json", manifest)
    record = {"status": "failed", "calls": []}
    stop = threading.Event()
    peak = {}
    phase = "reuse"
    process = psutil.Process()
    start = time.monotonic()

    def monitor():
        with (root / "resources.jsonl").open("w") as stream:
            while not stop.is_set():
                rss = 0
                for p in [process, *process.children(recursive=True)]:
                    try:
                        rss += p.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                mib = rss / 1024**2
                peak[phase] = max(peak.get(phase, 0), mib)
                stream.write(
                    json.dumps(
                        {
                            "seconds": time.monotonic() - start,
                            "phase": phase,
                            "process_tree_rss_mib": mib,
                        }
                    )
                    + "\n"
                )
                stream.flush()
                stop.wait(0.1)

    def call(name, action):
        nonlocal phase
        phase = name
        before = time.monotonic()
        result = action()
        record["calls"].append({"phase": phase, "seconds": time.monotonic() - before})
        print(record["calls"][-1], flush=True)
        return result

    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    out = root / "run"
    try:
        audit = call("reuse", lambda: reuse_packing(source, out, raw))
        packing_sha = digest(out / "packing/checkpoint.json")
        call(
            "assignment",
            lambda: run_recipe(raw, out, stop_after="assignment", **engines),
        )
        report = json.loads((out / "assignment/assignment.json").read_text())
        if (
            len(report["site_groups"]) != audit["atoms"]
            or report["topology_implementation"]["algorithm"] != "indexed-v1"
        ):
            raise ValueError("Unexpected atom count or topology algorithm")
        energy, forces, xyz, box = call(
            "singlepoint",
            lambda: evaluate(
                out / "assignment", root / "singlepoint", engines["lammps"], 0
            ),
        )
        order = site_order(report["site_groups"], audit["atoms"])
        with np.load(out / "packing/coordinates.npz") as packed:
            if not np.allclose(
                xyz, packed["xyz"][order], rtol=0, atol=1e-7
            ) or not np.allclose(box, packed["box"], rtol=0, atol=1e-9):
                raise ValueError("Native export changed coordinates or periodic box")
        if (
            forces.shape != (audit["atoms"], 3)
            or not np.isfinite(forces).all()
            or not np.isfinite(energy).all()
        ):
            raise ValueError("Native singlepoint has nonfinite or missing particles")
        assignment_sha = digest(out / "assignment/checkpoint.json")
        call("replay", lambda: run_recipe(raw, out, stop_after="assignment", **engines))
        if (
            digest(out / "assignment/checkpoint.json") != assignment_sha
            or digest(out / "packing/checkpoint.json") != packing_sha
        ):
            raise ValueError("Replay changed completed checkpoints")
        record.update(
            status="passed",
            atoms=audit["atoms"],
            chains=audit["chains"],
            model=report["model"],
            topology_implementation=report["topology_implementation"],
            energy_components_kcal_mol=energy.tolist(),
            max_abs_force_kcal_mol_A=float(np.max(np.abs(forces))),
            packing_checkpoint_sha256=packing_sha,
            assignment_checkpoint_sha256=assignment_sha,
            replay_unchanged=True,
            mapped_coordinates_and_box_preserved=True,
            md_equilibrium="unmeasured",
        )
    except Exception as exc:  # noqa: BLE001 - preserve failed validation
        record.update(
            error_type=type(exc).__name__, diagnostic=str(exc), failed_phase=phase
        )
    finally:
        stop.set()
        thread.join()
        record.update(seconds=time.monotonic() - start, peak_process_tree_rss_mib=peak)
        write_json(root / "results.json", record)
    verified = (
        source_inventory(Path(binding["source_root"])) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and digest(helper) == manifest["helper_sha256"]
        and digest(source / "packing/checkpoint.json")
        == manifest["source_packing_sha256"]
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
