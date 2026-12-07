"""Advance a frozen large-box compression trial to an explicit recovery point."""

import argparse
import fcntl
import json
import os
import signal
import threading
import time
from pathlib import Path
from unittest.mock import patch

import psutil

from island.conformations.periodic_geometry import audit_periodic_geometry
from island.workflows.recipe import digest, run_recipe, write_json
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_reuse import reuse_packing
from scripts.archive_j157 import verify_files
from scripts.validate_j157 import provenance, source_inventory
from scripts.validate_j159 import protocol


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", required=True, type=Path)
    parser.add_argument("--packmol", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--through",
        choices=["nvt", *[f"compression-{i:04d}" for i in range(1, 9)], "npt"],
        default="compression-0001",
    )
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    root = args.output.resolve()
    if args.resume and not root.is_dir():
        parser.error("Resume requires an existing trial")
    root.mkdir(parents=True, exist_ok=args.resume)
    lock = (root / ".driver.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    source = args.source.resolve()
    raw = json.loads((source / "recipe.json").read_text())
    reference = protocol("PE", 2026)
    raw.update(md=reference["md"], compression=reference["compression"])
    raw["md"]["lammps_threads"] = args.threads
    cfg = PolymerRecipe.from_dict(raw)
    engines = {k: getattr(args, k).resolve() for k in ("lammps", "packmol")}
    binding = provenance()
    driver = Path(__file__).resolve()
    helper = driver.with_name("validate_j159.py")
    manifest = {
        "source": str(source),
        "recipe": cfg.payload(),
        "provenance": binding,
        "driver_sha256": digest(driver),
        "driver_path": str(driver.relative_to(Path(binding["source_root"]))),
        "protocol_helper_sha256": digest(helper),
        "source_packing_sha256": digest(source / "packing/checkpoint.json"),
        "engines": {
            k: {"path": str(v), "sha256": digest(v)} for k, v in engines.items()
        },
        "rss": "sum of controller and recursive live child RSS, sampled every 0.1 s; shared pages may be counted twice",
    }
    if args.resume:
        previous = json.loads((root / "receipt.json").read_text())
        if (
            not previous["source_verified_after_run"]
            or previous["manifest_sha256"] != digest(root / "manifest.json")
            or previous["results_sha256"] != digest(root / "results.json")
        ):
            raise ValueError("Resume requires a completed, verified invocation receipt")
        original = json.loads((root / "manifest.json").read_text())
        for key in (
            "source",
            "recipe",
            "driver_sha256",
            "protocol_helper_sha256",
            "source_packing_sha256",
            "engines",
        ):
            if original[key] != manifest[key]:
                raise ValueError("Resume changed frozen inputs: " + key)
        if original["provenance"]["source_files"] != binding["source_files"]:
            raise ValueError("Resume changed package source")
        prior_result = json.loads((root / "results.json").read_text())
        for relative, expected in prior_result.get("checkpoints", {}).items():
            if digest(root / "run" / relative) != expected:
                raise ValueError("Previously accepted checkpoint changed: " + relative)
        manifest = original
    else:
        write_json(root / "manifest.json", manifest)
    invocations = root / "invocations"
    invocations.mkdir(exist_ok=True)
    invocation = invocations / f"{len(list(invocations.iterdir())) + 1:04d}"
    invocation.mkdir()
    write_json(
        invocation / "request.json",
        {"through": args.through, "resume": args.resume, "provenance": binding},
    )
    record = {"status": "running", "through": args.through, "stages": [], "audits": []}
    phase = "reuse"
    peaks = {}
    stop = threading.Event()
    process = psutil.Process(os.getpid())
    monitor_error = {}

    def observe():
        with (invocation / "resources.jsonl").open("w") as stream:
            while not stop.is_set():
                total = 0
                for child in [process, *process.children(recursive=True)]:
                    try:
                        total += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                rss = total / 1024**2
                peaks[phase] = max(peaks.get(phase, 0), rss)
                stream.write(
                    json.dumps(
                        {
                            "seconds": time.monotonic() - started,
                            "phase": phase,
                            "process_tree_rss_mib": rss,
                        }
                    )
                    + "\n"
                )
                stream.flush()
                stop.wait(0.1)

    def monitor():
        try:
            observe()
        except Exception as exc:  # noqa: BLE001 - never silently lose sampling
            monitor_error["diagnostic"] = str(exc)
            os.kill(os.getpid(), signal.SIGINT)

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

    started = time.monotonic()
    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    out = root / "run"
    try:
        with patch(
            "island.conformations.periodic_geometry.audit_periodic_geometry", audited
        ):
            if not args.resume:
                step("reuse", lambda: reuse_packing(source, out, cfg))
            for name in ("assignment", "nvt"):
                step(
                    name,
                    lambda name=name: run_recipe(cfg, out, stop_after=name, **engines),
                )
            saved = None
            count = (
                8
                if args.through == "npt"
                else 0
                if args.through == "nvt"
                else int(args.through.rsplit("-", 1)[1])
            )
            existing = sorted(out.glob("compression-*/checkpoint.json"))
            if any(int(p.parent.name.rsplit("-", 1)[1]) > count for p in existing):
                raise ValueError(
                    "Cannot request an endpoint earlier than an existing checkpoint"
                )
            for index in range(1, count + 1):
                name = f"compression-{index:04d}"
                if (out / name / "checkpoint.json").exists():
                    verify_files(
                        out / name,
                        json.loads((out / name / "checkpoint.json").read_text()),
                    )
                else:
                    result = step(
                        name,
                        lambda: run_recipe(
                            cfg, out, stop_after="compression", **engines
                        ),
                    )
                    if result != {"status": "paused", "stage": name}:
                        raise ValueError(f"Unexpected pause: {result}")
                first = out / "compression-0001/checkpoint.json"
                saved = digest(first) if saved is None else saved
                if digest(first) != saved:
                    raise ValueError("First compression checkpoint changed")
            if args.through == "npt":
                step("npt", lambda: run_recipe(cfg, out, stop_after="npt", **engines))
            for path in out.glob("*/checkpoint.json"):
                verify_files(path.parent, json.loads(path.read_text()))
            before = {
                str(p.relative_to(out)): digest(p)
                for p in out.glob("*/checkpoint.json")
            }
            replay_through = "npt" if args.through == "npt" else "nvt"
            step(
                "replay",
                lambda: run_recipe(cfg, out, stop_after=replay_through, **engines),
            )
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
                first_checkpoint_sha256=saved,
                replay_through=replay_through,
                completed_replay_unchanged=True,
                checkpoints=after,
            )
    except (Exception, KeyboardInterrupt) as exc:  # noqa: BLE001 - retain failures
        record.update(
            status="failed", error_type=type(exc).__name__, diagnostic=str(exc)
        )
    finally:
        stop.set()
        thread.join()
        record.update(
            seconds=time.monotonic() - started,
            peak_process_tree_rss_mib=peaks,
            monitor_error=monitor_error,
        )
        if monitor_error:
            record["status"] = "failed"
        write_json(root / "results.json", record)
        write_json(invocation / "results.json", record)
    verified = (
        source_inventory(Path(binding["source_root"])) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and digest(helper) == manifest["protocol_helper_sha256"]
        and digest(source / "packing/checkpoint.json")
        == manifest["source_packing_sha256"]
        and all(
            digest(v) == manifest["engines"][k]["sha256"] for k, v in engines.items()
        )
    )
    write_json(
        invocation / "receipt.json",
        {
            "source_verified_after_run": verified,
            "results_sha256": digest(invocation / "results.json"),
            "request_sha256": digest(invocation / "request.json"),
            "resources_sha256": digest(invocation / "resources.jsonl"),
        },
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
