"""Check all frozen 100k compression boundaries, including the final NPT restart."""

import argparse
import json
import re
from itertools import pairwise
from pathlib import Path

from scripts.archive_j157 import digest, load, verify_files, write
from scripts.check_j159_continuation import check, compare_frames, first_frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Output must be new")
    trial = args.trial.resolve()
    manifest, result, receipt = (
        load(trial / f"{n}.json") for n in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(trial / "manifest.json")
        or receipt["results_sha256"] != digest(trial / "results.json")
        or result["status"] != "passed"
        or result["through"] != "npt"
    ):
        raise ValueError("A completed frozen NPT invocation is required")
    verify_files(
        Path(manifest["provenance"]["source_root"]),
        manifest["provenance"]["source_files"],
    )
    run = trial / "run"
    names = ["nvt", *[f"compression-{i:04d}" for i in range(1, 9)], "npt"]
    boundaries = [
        check(run / parent, run / child) for parent, child in pairwise(names[:-1])
    ]
    parent, child = run / names[-2], run / names[-1]
    if digest(parent / "final.restart") != digest(child / "start.restart"):
        raise ValueError("NPT restart bytes differ from the final compression")
    boundaries.append(
        {
            "parent": parent.name,
            "child": child.name,
            "restart_bytes_identical": True,
            "restart_sha256": digest(child / "start.restart"),
            **compare_frames(
                first_frame(parent / "final.dump"),
                first_frame(child / "trajectory.lammpstrj"),
            ),
            "scope": "physical restart state; NVT to NPT explicitly changes the thermostat/barostat ensemble",
        }
    )
    endpoints = {}
    for name in names:
        stage = run / name
        verify_files(stage, load(stage / "checkpoint.json"))
        audit = load(stage / "periodic-geometry.json")
        if audit["status"] != "passed":
            raise ValueError("Endpoint geometry did not pass: " + name)
        endpoints[name] = {"native": load(stage / "result.json"), "geometry": audit}
    for relative, sha in result["checkpoints"].items():
        if digest(run / relative) != sha:
            raise ValueError("Final checkpoint inventory changed")
    (minimization_reason,) = re.findall(
        r"Stopping criterion = ([^\n]+)", (run / "nvt/screen.log").read_text()
    )
    report = {
        "status": "passed",
        "through": "npt",
        "compression_stages": 8,
        "boundaries": boundaries,
        "endpoints": endpoints,
        "checkpoints": result["checkpoints"],
        "minimization_stopping_criterion": minimization_reason.strip(),
        "minimization_force_tolerance_stop": minimization_reason.strip()
        == "force tolerance",
        "equilibrium": "unmeasured",
        "ring_threading": "unmeasured",
        "physical_validation": "unmeasured",
        "driver_sha256": digest(Path(__file__)),
    }
    write(args.output, report)
    print(
        json.dumps(
            {
                k: v
                for k, v in report.items()
                if k not in ("boundaries", "endpoints", "checkpoints")
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
