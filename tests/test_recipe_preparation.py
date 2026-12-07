"""Preparation budgets and acceptance must not silently certify equilibrium."""

import json
import os
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from test_phase_4j159 import recipe

from island.workflows.recipe import digest, run_recipe
from island.workflows.recipe_config import PolymerRecipe, RecipeMD
from island.workflows.recipe_model import execution_binding
from island.workflows.recipe_preparation import (
    RecipeMinimization,
    RecipePreparation,
    assess,
)


@pytest.mark.parametrize(
    "settings",
    [
        {"style": "fire"},
        {"max_iterations": True},
        {"max_evaluations": 0},
        {"dmax_A": float("nan")},
        {"energy_tolerance": -1},
        {"force_tolerance_kcal_mol_A": 0, "energy_tolerance": 0},
        {"require_force_convergence": "true"},
        {"require_force_convergence": True, "force_tolerance_kcal_mol_A": 0},
    ],
)
def test_invalid_minimization(settings):
    with pytest.raises(ValueError):
        RecipeMinimization(**settings)


@pytest.mark.parametrize(
    "settings",
    [
        {},
        {"initial_hold_steps": -1},
        {"initial_hold_steps": True},
        {"initial_hold_steps": 100, "window_samples": 1},
        {"initial_hold_steps": 100, "temperature_tolerance_k": float("inf")},
        {"initial_hold_steps": 100, "require_temperature": 1},
    ],
)
def test_invalid_preparation(settings):
    with pytest.raises(ValueError):
        RecipePreparation(**settings)


def test_old_recipe_and_execution_binding_byte_identity():
    cfg = PolymerRecipe.from_dict(recipe())
    assert not {"preparation", "minimization"} & cfg.payload()["md"].keys()
    # Historical payload plus the identity computed by frozen commit 146b02c.
    old = json.loads(
        (
            Path(__file__).resolve().parents[1]
            / "docs/evidence/phase_4j159_large_compression/manifest.json"
        ).read_text()
    )["recipe"]
    parsed = PolymerRecipe.from_dict(old)
    assert parsed.payload() == old
    binding = execution_binding(cfg.forcefield, {"gaff2.json": "test"}, cfg.md)
    assert not {"preparation", "minimization"} & binding["numerics"].keys()
    assert (
        binding["identity_sha256"]
        == "00c4f97a0219ccebb31c1f9d84a55020efab028c1c02959b040e0e9865fecd84"
    )
    altered = replace(cfg.md, minimization={"max_iterations": 1})
    assert (
        execution_binding(cfg.forcefield, {"gaff2.json": "test"}, altered)[
            "identity_sha256"
        ]
        != binding["identity_sha256"]
    )


def test_preparation_roundtrip_and_alignment():
    raw = recipe()
    raw["md"].update(
        minimization={},
        preparation={"initial_hold_steps": 100, "compression_hold_steps": 40},
    )
    cfg = PolymerRecipe.from_dict(raw)
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()
    raw["md"]["preparation"]["initial_hold_steps"] = 101
    with pytest.raises(ValueError, match="align"):
        PolymerRecipe.from_dict(raw)
    raw["md"]["preparation"]["initial_hold_steps"] = 100
    raw.pop("packing")
    with pytest.raises(ValueError, match="packing audit"):
        PolymerRecipe.from_dict(raw)


def samples(temperatures):
    return np.array(
        [[20 * i, t, -100 + i, 1, 0.15, 1000] for i, t in enumerate(temperatures)],
        float,
    )


def test_window_not_endpoint_and_not_equilibration():
    cfg = RecipePreparation(
        initial_hold_steps=80, window_samples=4, temperature_tolerance_k=10
    )
    md = RecipeMD(sample_every=20)
    decision = assess(samples([300, 200, 200, 200, 300]), cfg, md, 80)
    assert not decision[
        "advance_allowed"
    ]  # one target endpoint cannot pass a cold window
    decision = assess(samples([200, 295, 300, 305, 300]), cfg, md, 80)
    assert decision["advance_allowed"]
    assert not decision["stationarity_passed"]
    assert decision["equilibrium"] == "unmeasured"
    short = assess(samples([300, 300, 300]), cfg, md, 40)
    assert (
        not short["advance_allowed"] and short["stop_reason"] == "hold_budget_exhausted"
    )


@pytest.mark.parametrize("damage", ["missing", "nonfinite", "volume"])
def test_invalid_hold_samples_fail(damage):
    data = samples([300] * 5)
    if damage == "missing":
        data = data[:-1]
    elif damage == "nonfinite":
        data[2, 2] = np.nan
    else:
        data[2, 5] = 1001
    with pytest.raises(ValueError):
        assess(
            data,
            RecipePreparation(initial_hold_steps=80),
            RecipeMD(sample_every=20),
            80,
        )


native = pytest.mark.skipif(
    not all(os.getenv(k) for k in ("ISLAND_ASSIGNMENT_LAMMPS", "ISLAND_PACKMOL")),
    reason="native engines required",
)


def engines():
    return {
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        "packmol": os.environ["ISLAND_PACKMOL"],
    }


@native
def test_native_holds_checkpoint_and_replay(tmp_path):
    raw = recipe()
    raw["md"].update(
        minimization={"max_iterations": 50},
        preparation={
            "initial_hold_steps": 80,
            "compression_hold_steps": 80,
            "window_samples": 4,
            "temperature_tolerance_k": 1000,
        },
    )
    out = tmp_path / "prepared"
    assert (
        run_recipe(raw, out, stop_after="thermalization", **engines())["stage"]
        == "thermalization"
    )
    saved = digest(out / "thermalization/checkpoint.json")
    record = json.loads((out / "nvt/minimization.json").read_text())
    assert record["complete"] and record["iterations"] <= 50
    assert (
        record["system_force_two_norm_kcal_mol_A"]
        >= record["maximum_atomic_force_norm_kcal_mol_A"]
        >= record["maximum_force_component_kcal_mol_A"]
    )
    assert (
        run_recipe(raw, out, stop_after="compression", **engines())["stage"]
        == "compression-hold-0001"
    )
    assert not (out / "compression-0002").exists()
    result = run_recipe(raw, out, **engines())
    assert result["status"] == "completed" and result["equilibrated"] == "unmeasured"
    assert result["total_md_time_fs"] == pytest.approx(72.0)
    assert digest(out / "thermalization/checkpoint.json") == saved
    assert json.loads((out / "compression-0002/compression.json").read_text())[
        "parent_checkpoint_sha256"
    ] == digest(out / "compression-hold-0001/checkpoint.json")
    assert run_recipe(raw, out, **engines()) == result
    raw["md"]["preparation"]["temperature_tolerance_k"] = 999
    with pytest.raises(ValueError, match="Recipe differs"):
        run_recipe(raw, out, **engines())


@native
def test_native_failed_temperature_gate_retains_completed_hold(tmp_path):
    raw = recipe()
    raw["md"]["preparation"] = {"initial_hold_steps": 40, "window_samples": 10}
    out = tmp_path / "cold"
    result = run_recipe(raw, out, **engines())
    assert result["status"] == "preparation_not_ready"
    assert (out / "thermalization/checkpoint.json").exists()
    assert not (out / "compression-0001").exists()
    saved = digest(out / "thermalization/checkpoint.json")
    assert run_recipe(raw, out, **engines()) == result
    assert digest(out / "thermalization/checkpoint.json") == saved
    assert result["checkpoint"] == "thermalization/final.restart"
    relocated = tmp_path / "relocated-cold"
    out.rename(relocated)
    assert run_recipe(raw, relocated, **engines()) == result


@native
def test_native_force_gate_stops_before_md(tmp_path):
    raw = recipe()
    raw["md"]["minimization"] = {
        "max_iterations": 1,
        "force_tolerance_kcal_mol_A": 1e-20,
        "require_force_convergence": True,
    }
    out = tmp_path / "unrelaxed"
    with pytest.raises(RuntimeError):
        run_recipe(raw, out, **engines())
    (failed,) = out.glob("failed-nvt-*")
    record = json.loads((failed / "minimization.json").read_text())
    assert record["complete"] and not record["force_tolerance_reached"]
    assert record["stopping_criterion"] == "max iterations"
    assert not (failed / "trajectory.lammpstrj").exists()
    assert not (out / "nvt/checkpoint.json").exists()


@native
def test_compression_hold_can_stop_the_next_ramp(tmp_path):
    raw = recipe()
    raw["md"]["preparation"] = {"compression_hold_steps": 40, "window_samples": 10}
    out = tmp_path / "ramp-gate"
    result = run_recipe(raw, out, stop_after="npt", **engines())
    assert result["status"] == "preparation_not_ready"
    assert result["stage"] == "compression-hold-0001"
    assert (out / "compression-0001/checkpoint.json").exists()
    assert not (out / "compression-0002").exists()
    saved = digest(out / "compression-hold-0001/checkpoint.json")
    assert run_recipe(raw, out, stop_after="npt", **engines()) == result
    assert digest(out / "compression-hold-0001/checkpoint.json") == saved


@native
def test_native_sd_can_pass_explicit_force_gate(tmp_path):
    raw = recipe()
    raw["md"]["minimization"] = {
        "style": "sd",
        "max_iterations": 2,
        "force_tolerance_kcal_mol_A": 1e9,
        "require_force_convergence": True,
    }
    out = tmp_path / "sd-contract"
    assert run_recipe(raw, out, stop_after="nvt", **engines())["stage"] == "nvt"
    report = json.loads((out / "nvt/minimization.json").read_text())
    assert report["settings"]["style"] == "sd"
    assert report["force_tolerance_reached"] and report["engine_completed"]
    # Deliberately loose threshold exercises the positive control, not relaxation quality.
    assert (out / "nvt/trajectory.lammpstrj").exists()
