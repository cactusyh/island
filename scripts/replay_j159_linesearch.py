"""Replay restored line-search diagnostics without invoking the native engine."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

import island
from island.workflows import recipe_minimization as diagnostic
from island.workflows.recipe import digest, write_json
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files


def load(path):
    return json.loads(path.read_text())


def inventory(root):
    return {str(p.relative_to(root)): digest(p) for p in root.rglob("*") if p.is_file()}


def replay_one(root, part, row, config, stage, lammps, parent=None):
    kwargs = {
        "lammps": lammps,
        "kspace_accuracy": config["kspace_accuracy"],
        "threads": config["threads"],
        "coulomb_table_bits": config.get("table"),
    }
    if config.get("line_search") is not None:
        kwargs["line_search"] = config["line_search"]
    if parent is not None:
        kwargs["start_from"] = parent
    settings = config["settings"] if "settings" in config else config["cg_settings"]
    return diagnostic.run_minimization(
        root / "inputs" / config["sample"] / "assignment",
        root / part / "run" / row["case"] / stage,
        RecipeMinimization(**settings),
        **kwargs,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restored", type=Path)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root = args.restored.resolve()
    source = root / "frozen-source"
    if Path(island.__file__).resolve() != source / "src/island/__init__.py":
        raise ValueError("Replay must load archived source")
    combined = load(root / "manifest.json")
    verify_files(source, combined["source_files"])
    before = (
        inventory(root / "line-panel")
        | inventory(root / "sd-cg")
        | inventory(root / "restarts")
    )
    line_manifest, line_rows = (
        load(root / "line-panel/manifest.json"),
        load(root / "line-panel/results.json"),
    )
    sd_manifest, sd_rows = (
        load(root / "sd-cg/manifest.json"),
        load(root / "sd-cg/results.json"),
    )
    restart_manifest, restart_rows = (
        load(root / "restarts/manifest.json"),
        load(root / "restarts/results.json"),
    )
    with patch.object(
        diagnostic, "invoke", side_effect=AssertionError("Unexpected native invocation")
    ) as native:
        for row in line_rows:
            config = line_manifest["cases"][row["case"]]
            result = replay_one(root, "line-panel", row, config, "", args.lammps)
            if result != row["result"]:
                raise ValueError("Line-search result changed")
        for row in sd_rows:
            config = sd_manifest["cases"][row["case"]]
            sd_config = dict(config)
            sd_config["settings"] = config["sd_settings"]
            sd_config["line_search"] = None
            sd = replay_one(root, "sd-cg", row, sd_config, "sd", args.lammps)
            cg_config = dict(config)
            cg_config["settings"] = config["cg_settings"]
            cg = replay_one(
                root,
                "sd-cg",
                row,
                cg_config,
                "cg",
                args.lammps,
                root / "sd-cg/run" / row["case"] / "sd",
            )
            if sd != row["sd"] or cg != row["cg"]:
                raise ValueError("SD to CG result changed")
        for row in restart_rows:
            config = restart_manifest["cases"][row["case"]]
            parent = None
            for stage in row["stages"]:
                current = replay_one(
                    root,
                    "restarts",
                    row,
                    config,
                    f"stage-{stage['stage']:02d}",
                    args.lammps,
                    parent,
                )
                if current != stage["result"]:
                    raise ValueError("Restart result changed")
                parent = (
                    root / "restarts/run" / row["case"] / f"stage-{stage['stage']:02d}"
                )
    if before != (
        inventory(root / "line-panel")
        | inventory(root / "sd-cg")
        | inventory(root / "restarts")
    ):
        raise ValueError("Replay changed diagnostic artifacts")
    for path in root.rglob("checkpoint.json"):
        verify_files(path.parent, load(path))
    trace = load(root / "trace/trace-binding.json")
    if trace["trace_sha256"] != digest(
        root / "trace/minimization/linesearch-trace.json"
    ):
        raise ValueError("Trace result changed")
    write_json(
        root / "replay-receipt.json",
        {
            "status": "passed",
            "native_invocations": native.call_count,
            "line_search_cases": len(line_rows),
            "sd_cg_cases": len(sd_rows),
            "restart_cases": len(restart_rows),
            "trace_reused": True,
            "verified_checkpoints": len(list(root.rglob("checkpoint.json"))),
            "diagnostic_artifacts_unchanged": True,
        },
    )
    print((root / "replay-receipt.json").read_text())


if __name__ == "__main__":
    main()
