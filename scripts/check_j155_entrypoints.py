"""Verify model parity, periodic MD and historical checkpoint continuation.

Run with the installed package in a fresh environment (unset PYTHONPATH).
--legacy-source points at the src directory archived from commit 4206e3d.
"""

import argparse
import importlib.metadata
import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.chemistry import from_rdkit
from island.core import SimulationBox
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_graph import _section
from island.forcefields.models import PFPE_MODEL, dependencies
from island.workflows.recipe import digest, run_recipe
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_md import radonpy_input
from island.workflows.recipe_preflight import finite_graphs, preflight_recipe


def recipe(family, model=None):
    ff = {"name": family}
    if model:
        ff["model"] = model
    if family in ("gaff", "gaff2"):
        ff["charge"] = "gasteiger"
    return {
        "architecture": "homopolymer",
        "polymer": {
            "repeat_units": {"A": "*CC*"},
            "dp": 3,
            "end_groups": ["*C", "*C"],
        },
        "chains": 2,
        "density_g_cm3": 0.3,
        "seed": 173,
        "forcefield": ff,
        "md": {
            "nvt_steps": 20,
            "npt_steps": 20,
            "production_steps": 20,
            "sample_every": 10,
            "segment_steps": 20,
            "timestep_fs": 0.1,
        },
    }


def numerical_rows(data, params):
    sections = {}
    for name in ("Masses", "Atoms", "Bonds", "Angles", "Dihedrals", "Impropers"):
        sections[name] = [
            line.split("#", 1)[0].split() for line in _section(data, name).splitlines()
        ]
    sections["parameters"] = [
        line.split("#", 1)[0].split()
        for line in params.splitlines()
        if re.match(
            r"^(?:pair|bond|angle|dihedral|improper)_(?:coeff|style)|^pair_modify|^special_bonds",
            line,
        )
    ]
    return sections


def packed_graph(root):
    (mol,) = Chem.JSONToMols((root / "packing/molecule.json").read_text())
    with np.load(root / "packing/coordinates.npz") as state:
        xyz, box = state["xyz"], state["box"]
    conf = Chem.Conformer(len(xyz))
    for i, position in enumerate(xyz):
        conf.SetAtomPosition(i, position)
    mol.AddConformer(conf)
    graph = from_rdkit(mol).system
    graph.box = SimulationBox(*box)
    return graph, box


def check_case(name, payload, out, engines):
    out.mkdir()
    ff = payload["forcefield"]
    doctor = dependencies(
        ff["name"], model=ff.get("model"), charge=ff.get("charge"), **engines
    )
    assert doctor["simulation_dependencies_found"], doctor
    (out / "doctor.json").write_text(json.dumps(doctor, indent=2) + "\n")
    pre = preflight_recipe(payload, out / "preflight")
    assert pre["all_checked_graphs_assigned"], pre
    _, build = next(finite_graphs(PolymerRecipe.from_dict(payload)))
    options = {k: v for k, v in ff.items() if k != "name"}
    assigned = assign_polymer_parameters(
        build(), ff["name"], seed=payload["seed"], **options
    )
    assert assigned.model == pre["model"]
    run = out / "run"
    run_recipe(payload, run, stop_after="nvt", **engines)
    result = run_recipe(payload, run, **engines)
    assert result["status"] == "completed", result
    assert result["model"] == pre["model"] == result["assignment"]["model"]
    assert run_recipe(payload, run, **engines) == result
    graph, box = packed_graph(run)
    packed = assign_polymer_parameters(
        graph, ff["name"], seed=payload["seed"], **options
    )
    data, params = (
        radonpy_input(packed, box)
        if ff["name"] in ("gaff", "gaff2")
        else (packed.data, packed.parameters)
    )
    assert numerical_rows(data, params) == numerical_rows(
        (run / "assignment/system.data").read_text(),
        (run / "assignment/system.params").read_text(),
    )
    accuracy = 1e-6 if ff.get("model") == PFPE_MODEL else 1e-5
    for stage in ("nvt", "npt", "production"):
        text = (run / stage / "md.in").read_text()
        actual = float(re.search(r"^kspace_style pppm (\S+)", text, re.MULTILINE)[1])
        assert actual == accuracy, (name, actual)
        assert (
            result["stages"][("nvt", "npt", "production").index(stage)][
                "execution_identity_sha256"
            ]
            == result["execution"]["identity_sha256"]
        )
    return {
        "case": name,
        "model": result["model"],
        "assignment_parity": "passed",
        "complete_native_rows_parity": "passed",
        "preflight": "passed",
        "md": "passed",
        "resume": "passed",
        "pppm_accuracy": accuracy,
        "physical_validation": "unmeasured",
    }


def legacy_check(source, out, engines, payload):
    out.mkdir()
    source = source.resolve()
    assert (source / "island/workflows/recipe.py").exists()
    input_path = out / "legacy-input.json"
    input_path.write_text(json.dumps(payload))
    run = out / "legacy-run"
    script = """import json,sys
from island.workflows.recipe import run_recipe
run_recipe(json.load(open(sys.argv[1])),sys.argv[2],stop_after="nvt",lammps=sys.argv[3],packmol=sys.argv[4])
"""
    env = {**os.environ, "PYTHONPATH": str(source)}
    import sys

    process = subprocess.run(
        [
            sys.executable,
            "-c",
            script,
            str(input_path),
            str(run),
            engines["lammps"],
            engines["packmol"],
        ],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        env=env,
        check=False,
    )
    (out / "legacy-create.log").write_text(process.stdout)
    assert process.returncode == 0, process.stdout[-2000:]
    assert not (run / "field/execution.json").exists()
    before = digest(run / "nvt/final.restart")
    result = run_recipe(payload, run, **engines)
    assert result["status"] == "completed" and result["legacy_execution_binding"]
    assert result["execution"]["numerics"]["kspace_accuracy"] == 1e-5
    assert before == digest(run / "nvt/final.restart")
    assert run_recipe(payload, run, **engines) == result
    return {
        "source": str(source),
        "old_run_created": "passed",
        "continued": "passed",
        "saved_nvt_restart_preserved": True,
        "legacy_solver_accuracy": 1e-5,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--lammps", required=True)
    cli.add_argument("--packmol", required=True)
    cli.add_argument("--legacy-source", type=Path)
    args = cli.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    engines = {
        "lammps": str(Path(args.lammps).resolve()),
        "packmol": str(Path(args.packmol).resolve()),
    }
    rows = []
    for name, family, model in [
        ("gaff", "gaff", None),
        ("gaff2", "gaff2", None),
        ("pcff", "pcff", "pcff-polymer-v2"),
        ("opls", "opls", "opls-source-domains-v1"),
        ("pfpe", "opls", PFPE_MODEL),
    ]:
        payload = recipe(family, model)
        if name == "pfpe":
            payload["polymer"] = {
                "repeat_units": {"A": "*OC(F)(F)C(F)(F)*"},
                "dp": 3,
                "end_groups": ["*C(F)(F)F", "*F"],
            }
        rows.append(check_case(name, payload, args.output / name, engines))
        (args.output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
        print(name, "passed", flush=True)
    if args.legacy_source:
        legacy_results = []
        for name, family, model in [
            ("gaff", "gaff", None),
            ("gaff2", "gaff2", None),
            ("pcff", "pcff", "pcff-polymer-v2"),
            ("opls", "opls", "opls-source-domains-v1"),
            ("pfpe", "opls", PFPE_MODEL),
        ]:
            payload = recipe(family, model)
            if model is not None:
                payload["forcefield"].pop("model")
                if name == "pfpe":
                    payload["forcefield"]["backend"] = "pfpe"
                    payload["polymer"] = {
                        "repeat_units": {"A": "*OC(F)(F)C(F)(F)*"},
                        "dp": 3,
                        "end_groups": ["*C(F)(F)F", "*F"],
                    }
                else:
                    payload["forcefield"]["profile"] = model
            result = legacy_check(
                args.legacy_source, args.output / ("legacy-" + name), engines, payload
            )
            legacy_results.append({"case": name, **result})
            (args.output / "legacy-result.json").write_text(
                json.dumps(legacy_results, indent=2) + "\n"
            )
            print(name, "legacy continuation passed", flush=True)
    versions = {
        k: importlib.metadata.version(k)
        for k in ("island", "numpy", "scipy", "rdkit", "emc-pypi", "radonpy-pypi")
    }
    import sys

    import island

    (args.output / "environment.json").write_text(
        json.dumps(
            {
                "versions": versions,
                "island_path": island.__file__,
                "python": sys.executable,
                "PYTHONPATH": os.environ.get("PYTHONPATH"),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
