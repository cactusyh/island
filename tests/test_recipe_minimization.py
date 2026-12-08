"""Diagnostic force norms, strict rejection and immutable numerical comparisons."""

import json
import os
import shutil
from dataclasses import replace

import numpy as np
import pytest

from island.workflows.recipe import digest, run_recipe
from island.workflows.recipe_minimization import run_minimization
from island.workflows.recipe_preparation import RecipeMinimization, minimization_record


def test_force_norms_have_explicit_atom_and_component_normalization(
    tmp_path, monkeypatch
):
    from island.epoxy import dynamics

    (tmp_path / "screen.log").write_text(
        "Stopping criterion = force tolerance\nIterations, force evaluations = 2 3\n"
    )
    (tmp_path / "minimized.dump").write_text("fixture")
    forces = np.array([[3.0, 4.0, 0.0], [0.0, 0.0, 12.0]])
    monkeypatch.setattr(dynamics, "last_frame", lambda _: (0, None, None, None, forces))
    report = minimization_record(tmp_path, RecipeMinimization(), engine_completed=True)
    assert report["system_force_two_norm_kcal_mol_A"] == 13
    assert report["rms_atomic_force_kcal_mol_A"] == pytest.approx(13 / np.sqrt(2))
    assert report["rms_force_component_kcal_mol_A"] == pytest.approx(13 / np.sqrt(6))
    assert not report["force_tolerance_reached"]  # trust force data, not stop text
    forces[:] = 0
    report = minimization_record(
        tmp_path,
        RecipeMinimization(force_tolerance_kcal_mol_A=0),
        engine_completed=True,
    )
    assert not report["force_tolerance_reached"]  # zero disables this criterion


@pytest.mark.parametrize(
    "options",
    [
        {"kspace_accuracy": float("nan")},
        {"kspace_accuracy": 0},
        {"threads": True},
        {"sample_every": 0},
        {"coulomb_table_bits": True},
        {"coulomb_table_bits": 7},
        {"coulomb_table_bits": 17},
        {"coulomb_table_bits": 12.0},
        {"kspace_differentiation": "not-a-method"},
        {"line_search": "not-a-method"},
    ],
)
def test_invalid_diagnostic_numerics(tmp_path, options):
    with pytest.raises(ValueError):
        run_minimization(
            tmp_path / "source", tmp_path / "out", RecipeMinimization(), **options
        )


@pytest.mark.skipif(
    not all(os.getenv(k) for k in ("ISLAND_PACKMOL", "ISLAND_ASSIGNMENT_LAMMPS")),
    reason="native engines required",
)
def test_native_diagnostic_relocation_reuse_and_strict_gate(tmp_path, monkeypatch):
    from test_phase_4j159 import recipe

    from island.workflows import recipe_minimization as diagnostic

    engines = {
        "packmol": os.environ["ISLAND_PACKMOL"],
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
    }
    source = tmp_path / "source"
    run_recipe(recipe(), source, stop_after="assignment", **engines)
    cfg = RecipeMinimization(
        max_iterations=1,
        max_evaluations=10,
        energy_tolerance=0,
        force_tolerance_kcal_mol_A=1e-20,
    )
    out = tmp_path / "diagnostic"
    row = run_minimization(source / "assignment", out, cfg, lammps=engines["lammps"])
    assert row["status"] == "force_not_converged"
    assert row["engine_completed"] and row["energy_nonincrease"]
    assert row["box_unchanged"]
    script = (out / "minimization/minimize.in").read_text()
    assert "velocity all create" not in script and "fix bath" not in script
    before = digest(out / "minimization/checkpoint.json")
    moved = tmp_path / "moved"
    shutil.move(out, moved)
    with monkeypatch.context() as local:
        local.setattr(
            diagnostic, "invoke", lambda *a, **kw: pytest.fail("Native rerun on replay")
        )
        assert (
            run_minimization(
                source / "assignment", moved, cfg, lammps=engines["lammps"]
            )
            == row
        )
        assert digest(moved / "minimization/checkpoint.json") == before
        with pytest.raises(ValueError, match="binding changed"):
            run_minimization(
                source / "assignment",
                moved,
                cfg,
                lammps=engines["lammps"],
                kspace_accuracy=1e-7,
            )
    strict = tmp_path / "strict"
    with pytest.raises(RuntimeError):
        run_minimization(
            source / "assignment",
            strict,
            replace(cfg, require_force_convergence=True),
            lammps=engines["lammps"],
        )
    assert not (strict / "minimization").exists()
    (failed,) = strict.glob("failed-minimization-*")
    assert not json.loads((failed / "minimization.json").read_text())[
        "force_tolerance_reached"
    ]
    assert not (failed / "minimized.data").exists()
    numerical = tmp_path / "numerical"
    numerical_options = {"coulomb_table_bits": 0, "kspace_differentiation": "ad"}
    changed = run_minimization(
        source / "assignment",
        numerical,
        cfg,
        lammps=engines["lammps"],
        **numerical_options,
    )
    assert changed["engine_completed"]
    binding = json.loads((numerical / "binding/binding.json").read_text())
    assert binding["numerical_overrides"] == numerical_options
    assert "numerical_overrides" not in json.loads(
        (moved / "binding/binding.json").read_text()
    )
    continuation = tmp_path / "continuation"
    continuation_options = {
        **numerical_options,
        "line_search": "backtrack",
        "start_from": numerical,
    }
    continued = run_minimization(
        source / "assignment",
        continuation,
        cfg,
        lammps=engines["lammps"],
        **continuation_options,
    )
    assert digest(continuation / "minimization/system.data") == digest(
        numerical / "minimization/minimized.data"
    )
    assert continued["initial_force_two_norm_kcal_mol_A"] == pytest.approx(
        changed["minimization"]["system_force_two_norm_kcal_mol_A"], rel=1e-9
    )
    assert "restart_from" in json.loads(
        (continuation / "binding/binding.json").read_text()
    )
    with monkeypatch.context() as local:
        local.setattr(
            diagnostic, "invoke", lambda *a, **kw: pytest.fail("Native rerun")
        )
        assert (
            run_minimization(
                source / "assignment",
                numerical,
                cfg,
                lammps=engines["lammps"],
                **numerical_options,
            )
            == changed
        )
        assert (
            run_minimization(
                source / "assignment",
                continuation,
                cfg,
                lammps=engines["lammps"],
                **continuation_options,
            )
            == continued
        )
        with pytest.raises(ValueError, match="binding changed"):
            run_minimization(
                source / "assignment",
                continuation,
                cfg,
                lammps=engines["lammps"],
                **(continuation_options | {"start_from": moved}),
            )
        for override in ({"coulomb_table_bits": 12}, {"kspace_differentiation": "ik"}):
            with pytest.raises(ValueError, match="binding changed"):
                run_minimization(
                    source / "assignment",
                    numerical,
                    cfg,
                    lammps=engines["lammps"],
                    **(numerical_options | override),
                )
    saved_binding = tmp_path / "saved-binding"
    shutil.move(moved / "binding", saved_binding)
    with pytest.raises(ValueError, match="Unbound"):
        run_minimization(source / "assignment", moved, cfg, lammps=engines["lammps"])
    shutil.move(saved_binding, moved / "binding")
    (source / "assignment/system.params").write_text("changed")
    with pytest.raises(ValueError, match="Checkpoint content changed"):
        run_minimization(source / "assignment", moved, cfg, lammps=engines["lammps"])


def test_sensitivity_panel_keeps_threshold_and_exact_denominator():
    from scripts.validate_j159_minimization import cases

    panel = cases()
    assert len(panel) == 16
    assert sum(c["sample"] == "scale10944" for c in panel.values()) == 4
    assert {c["settings"]["force_tolerance_kcal_mol_A"] for c in panel.values()} == {
        0.1
    }
    assert all(c["settings"]["energy_tolerance"] == 0 for c in panel.values())
    assert all(c["threads"] == 2 for c in panel.values())
