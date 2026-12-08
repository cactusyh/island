"""Verify restored Coulomb diagnostics and reuse native checkpoints without LAMMPS."""

import argparse
from pathlib import Path
from unittest.mock import patch

import island
from island.epoxy.dynamics import last_frame
from island.workflows import recipe_minimization as diagnostic
from island.workflows.recipe import digest, write_json
from island.workflows.recipe_preparation import RecipeMinimization
from scripts.archive_j157 import verify_files
from scripts.archive_j159_coulomb import load, verify
from scripts.validate_j159_minimization import audit


def inventory(root):
    return {str(p.relative_to(root)): digest(p) for p in root.rglob("*") if p.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restored", type=Path)
    parser.add_argument("--lammps", required=True)
    args = parser.parse_args()
    root = args.restored.resolve()
    source = root / "frozen-source"
    if Path(island.__file__).resolve() != source / "src/island/__init__.py":
        raise ValueError("Replay must load the archived source")
    manifest = load(root / "manifest.json")
    verify_files(source, manifest["source_files"])
    for part, sha in manifest["parts"].items():
        if digest(root / part / "manifest.json") != sha:
            raise ValueError("Changed campaign manifest")
    receipt = load(root / "receipt.json")
    for name in ("manifest", "results", "summary"):
        if receipt[name + "_sha256"] != digest(root / f"{name}.json"):
            raise ValueError("Changed combined campaign result")
    probes, rows = verify(root, source)
    before = inventory(root / "minimization/run")
    configs = load(root / "minimization/manifest.json")["cases"]
    with patch.object(
        diagnostic, "invoke", side_effect=AssertionError("Unexpected native execution")
    ) as native:
        for row in rows:
            config = configs[row["case"]]
            result = diagnostic.run_minimization(
                root / "inputs" / row["sample"] / "assignment",
                root / "minimization/run" / row["case"],
                RecipeMinimization(**config["settings"]),
                lammps=args.lammps,
                kspace_accuracy=config["kspace_accuracy"],
                threads=config["threads"],
                coulomb_table_bits=config["table"],
            )
            if result != row["result"]:
                raise ValueError("Replayed native result changed")
    if before != inventory(root / "minimization/run"):
        raise ValueError("Replay changed native artifacts")
    checkpoints = list(root.rglob("checkpoint.json"))
    for path in checkpoints:
        verify_files(path.parent, load(path))
    for row in rows:
        directory = root / "audit" / row["case"]
        if (
            load(directory / "parent.json")["minimization_sha256"]
            != row["checkpoint_sha256"]
        ):
            raise ValueError("Geometry audit parent changed")
        for stage in ("initial", "minimized"):
            path = (
                root
                / "minimization/run"
                / row["case"]
                / "minimization"
                / f"{stage}.dump"
            )
            _, xyz, box, _, _ = last_frame(path)
            current = audit(root / "inputs" / row["sample"], xyz, box)
            if current != load(directory / f"{stage}-geometry.json"):
                raise ValueError("Recomputed periodic audit differs")
    verify_files(source, manifest["source_files"])
    write_json(
        root / "replay-receipt.json",
        {
            "status": "passed",
            "native_invocations": native.call_count,
            "minimization_replays": len(rows),
            "probe_cases_reanalyzed": len(probes),
            "single_point_results_reanalyzed": 108,
            "periodic_audits_recomputed": 2 * len(rows),
            "verified_checkpoints": len(checkpoints),
            "native_artifacts_unchanged": True,
        },
    )
    print((root / "replay-receipt.json").read_text())


if __name__ == "__main__":
    main()
