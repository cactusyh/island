"""Archive Coulomb consistency probes and paired minimization outside Git."""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import last_frame
from island.workflows.recipe import checkpoint, digest, write_json
from scripts.archive_j157 import bundle, verify_archive, verify_files
from scripts.probe_j159_coulomb import variants
from scripts.validate_j159_coulomb_minimization import cases
from scripts.validate_j159_minimization import audit


def load(path):
    return json.loads(path.read_text())


def verify_part(root, source, driver, expected):
    manifest, rows, receipt = (
        load(root / f"{n}.json") for n in ("manifest", "results", "receipt")
    )
    if (
        not receipt["source_verified_after_run"]
        or receipt["manifest_sha256"] != digest(root / "manifest.json")
        or receipt["results_sha256"] != digest(root / "results.json")
        or receipt["completed"] != len(expected)
        or [row["case"] for row in rows] != expected
        or manifest["driver_sha256"] != digest(source / driver)
    ):
        raise ValueError("Incomplete or changed campaign: " + root.name)
    verify_files(source, manifest["source_files"])
    verify_files(source, manifest["helper_sha256"])
    for path in root.rglob("checkpoint.json"):
        verify_files(path.parent, load(path))
    return manifest, rows


def verify(root, source):
    expected_probes = [
        f"{sample}-pppm{v['accuracy']:g}-table{v['table_bits']}-{v['differentiation']}"
        for sample in ("small2026", "small2027")
        for v in variants()
    ]
    pm, probes = verify_part(
        root / "probe", source, "scripts/probe_j159_coulomb.py", expected_probes
    )
    mm, rows = verify_part(
        root / "minimization",
        source,
        "scripts/validate_j159_coulomb_minimization.py",
        list(cases()),
    )
    if pm["variants"] != variants() or mm["cases"] != cases():
        raise ValueError("Changed fixed numerical panel")
    if pm["engine_sha256"] != mm["engine_sha256"]:
        raise ValueError("Probe and minimization engine differ")
    if load(root / "probe/receipt.json")["native_coordinate_evaluations"] != 108:
        raise ValueError("Changed single-point denominator")
    for path in (root / "inputs").rglob("checkpoint.json"):
        verify_files(path.parent, load(path))
    for sample, sha in pm["endpoints"].items():
        if digest(root / "probe/inputs" / sample / "checkpoint.json") != sha:
            raise ValueError("Changed probe endpoint")
    for row in probes:
        work = root / "probe/run" / row["case"]
        if load(work / "result.json") != row:
            raise ValueError("Probe summary differs from checkpoint")
        sample = row["case"].split("-")[0]
        for src, target in (
            ("minimized.data", "system.data"),
            ("system.params", "system.params"),
        ):
            if digest(root / "probe/inputs" / sample / src) != digest(work / target):
                raise ValueError("Probe inputs differ from endpoint")
        _, xyz, box, _, force0 = last_frame(
            root / "probe/inputs" / sample / "minimized.dump"
        )
        direction = force0 / np.linalg.norm(force0)
        energies = []
        for index, h in enumerate(pm["steps_A"]):
            _, coords, cell, _, force = last_frame(work / f"force-{index}.dump")
            delta = coords - xyz - h * direction
            delta -= box * np.rint(delta / box)
            if not np.array_equal(cell, box) or np.max(np.abs(delta)) > 1e-11:
                raise ValueError("Probe coordinates changed")
            energy = np.loadtxt(work / f"energy-{index}.txt")
            if energy.shape != (4,) or not np.isfinite(energy).all():
                raise ValueError("Invalid probe energies")
            energies.append(energy)
            if index == 0 and not np.isclose(
                -np.sum(force * direction),
                row["predicted_derivative"],
                rtol=0,
                atol=1e-12,
            ):
                raise ValueError("Probe force prediction differs")
        for index, derivative in zip(
            range(1, len(pm["steps_A"]), 2), row["derivatives"], strict=True
        ):
            h = pm["steps_A"][index + 1]
            central = (energies[index + 1] - energies[index]) / (2 * h)
            if h != derivative["h_A"] or not np.allclose(
                central,
                [
                    derivative[k]
                    for k in (
                        "central_total",
                        "central_lj",
                        "central_coul_real",
                        "central_coul_reciprocal",
                    )
                ],
                rtol=0,
                atol=1e-12,
            ):
                raise ValueError("Probe derivative differs from raw energies")
    for row in rows:
        if row["status"] != "completed":
            raise ValueError("Incomplete native minimization")
        work = root / "minimization/run" / row["case"]
        if (
            load(work / "minimization/result.json") != row["result"]
            or digest(work / "minimization/checkpoint.json") != row["checkpoint_sha256"]
        ):
            raise ValueError("Minimization result differs from checkpoint")
        binding = load(work / "binding/binding.json")
        source_assignment = root / "inputs" / row["sample"] / "assignment"
        if (
            digest(source_assignment / "checkpoint.json")
            != binding["source_checkpoint_sha256"]
        ):
            raise ValueError("Copied assignment differs from native source")
        verify_files(source_assignment, binding["input_sha256"])
    return probes, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("minimization", type=Path)
    parser.add_argument("original_campaign", type=Path)
    parser.add_argument("research", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    source = Path(__file__).resolve().parents[1]
    root, dest = args.trial.resolve(), args.destination.resolve()
    if root.is_relative_to(source) or dest.is_relative_to(source):
        raise ValueError("Raw evidence must be outside the repository")
    root.mkdir(parents=True, exist_ok=False)
    shutil.copytree(args.probe, root / "probe")
    shutil.copytree(args.minimization, root / "minimization")
    for sample in ("small2026", "small2027", "scale10944"):
        shutil.copytree(
            args.original_campaign / "inputs" / sample, root / "inputs" / sample
        )
    shutil.copytree(args.research, root / "research")
    for name, record in load(root / "research/sources.json").items():
        if digest(root / "research" / name) != record["sha256"]:
            raise ValueError("Upstream research source changed")
    probes, rows = verify(root, source)
    (root / "audit").mkdir()
    for row in rows:
        work = root / "minimization/run" / row["case"] / "minimization"
        with checkpoint(root / "audit", row["case"]) as (out, _):
            reports = {}
            for name in ("initial", "minimized"):
                _, xyz, box, _, _ = last_frame(work / f"{name}.dump")
                reports[name] = audit(root / "inputs" / row["sample"], xyz, box)
                write_json(out / f"{name}-geometry.json", reports[name])
            write_json(
                out / "parent.json", {"minimization_sha256": row["checkpoint_sha256"]}
            )
    files = set(load(root / "probe/manifest.json")["source_files"])
    files.update(load(root / "probe/manifest.json")["helper_sha256"])
    files.update(
        {
            "scripts/probe_j159_coulomb.py",
            "scripts/validate_j159_coulomb_minimization.py",
            "scripts/validate_j159_minimization.py",
            "scripts/archive_j159_coulomb.py",
            "scripts/replay_j159_coulomb.py",
        }
    )
    for name in files:
        target = root / "frozen-source" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, target)
    write_json(
        root / "manifest.json",
        {
            "source_files": {name: digest(source / name) for name in sorted(files)},
            "engine_sha256": load(root / "probe/manifest.json")["engine_sha256"],
            "parts": {
                name: digest(root / name / "manifest.json")
                for name in ("probe", "minimization")
            },
        },
    )
    write_json(root / "results.json", rows)
    summary = {
        "probe_cases": len(probes),
        "single_point_evaluations": 108,
        "minimization_cases": len(rows),
        "diagnostics_completed": len(rows),
        "force_converged": sum(
            row["result"]["minimization"]["force_tolerance_reached"] for row in rows
        ),
        "geometry_passed": sum(
            load(root / "audit" / row["case"] / "initial-geometry.json")["status"]
            == load(root / "audit" / row["case"] / "minimized-geometry.json")["status"]
            == "passed"
            for row in rows
        ),
        "energy_nonincrease": sum(row["result"]["energy_nonincrease"] for row in rows),
        "probe_rows": probes,
        "minimization_rows": [
            {
                "case": row["case"],
                "force_two_norm": row["result"]["minimization"][
                    "system_force_two_norm_kcal_mol_A"
                ],
                "stop": row["result"]["minimization"]["stopping_criterion"],
                "iterations": row["result"]["minimization"]["iterations"],
                "seconds": row["result"]["seconds"],
            }
            for row in rows
        ],
        "scope": "numerical diagnosis; equilibrium and physical validation unmeasured",
    }
    write_json(root / "summary.json", summary)
    write_json(
        root / "receipt.json",
        {
            "source_verified_after_run": True,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
            "summary_sha256": digest(root / "summary.json"),
        },
    )
    dest.mkdir(parents=True, exist_ok=False)
    payloads = [p for p in root.rglob("*") if p.is_file()]
    inventory = {
        "diagnostics-raw.tar.gz": bundle(
            root, payloads, dest / "diagnostics-raw.tar.gz"
        )
    }
    write_json(dest / "archive-manifest.json", inventory)
    for name in ("manifest", "results", "summary", "receipt"):
        shutil.copyfile(
            root / f"{name}.json",
            dest / ("campaign-receipt.json" if name == "receipt" else f"{name}.json"),
        )
    write_json(
        dest / "receipt.json",
        {
            "files": {p.name: digest(p) for p in dest.iterdir()},
            "omitted": "External engine and force-field installations",
        },
    )
    print("verified_archive_members", verify_archive(dest))


if __name__ == "__main__":
    main()
