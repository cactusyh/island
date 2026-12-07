import os

import pytest

from island.workflows.recipe_packing import RecipePacking
from scripts.packmol_progress import Progress


def test_relocation_option_is_explicit_and_strict():
    assert RecipePacking().packmol_disable_movebad is False
    assert RecipePacking(packmol_disable_movebad=True).packmol_disable_movebad is True
    with pytest.raises(ValueError, match="boolean"):
        RecipePacking(packmol_disable_movebad="false")


def test_partial_writes_and_best_objective_not_last_objective():
    p = Progress()
    assert p.feed("Starting GENCAN lo") == []
    assert p.feed("op: 1\nFunction value from last GENCAN loop: f = .25D+02") == []
    assert p.feed("\n")[0]["best_observed_objective"] == 25
    for index, value in ((2, 40), (3, 30)):
        (row,) = p.feed(
            f"Starting GENCAN loop: {index}\nFunction value from last GENCAN loop: f = {value}\n"
        )
    assert row["stagnant_loops"] == 2
    assert row["best_observed_objective"] == 25
    (row,) = p.feed(
        "Starting GENCAN loop: 4\nFunction value from last GENCAN loop: f = .1E-02\n"
    )
    assert row["stagnant_loops"] == 0 and row["completed_loops"] == 4


@pytest.mark.parametrize("value", ["NaN", "Infinity", "-1"])
def test_invalid_objectives_are_not_progress(value):
    with pytest.raises(ValueError):
        Progress().feed(
            f"Starting GENCAN loop: 1\nFunction value from last GENCAN loop: f = {value}\n"
        )


@pytest.mark.skipif(
    not all(
        os.getenv(k)
        for k in ("ISLAND_PACKMOL", "ISLAND_ASSIGNMENT_LAMMPS")
    ),
    reason="native engines required",
)
def test_recipe_records_disabled_relocation_and_reuses_checkpoint(tmp_path):

    from island.workflows.recipe import digest, run_recipe

    raw = {
        "architecture": "homopolymer",
        "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 6},
        "chains": 2,
        "density_g_cm3": 0.15,
        "seed": 2026,
        "conformation": {"method": "graph_templates"},
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "packing": {"packmol_timeout_seconds": None, "packmol_disable_movebad": True},
    }
    out = tmp_path / "run"
    engines = {
        "packmol": os.environ["ISLAND_PACKMOL"],
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
    }
    assert run_recipe(raw, out, stop_after="packing", **engines)["stage"] == "packing"
    assert (out / "packing/pack.in").read_text().startswith("disable_movebad\n")
    saved = digest(out / "packing/checkpoint.json")
    run_recipe(raw, out, stop_after="packing", **engines)
    assert digest(out / "packing/checkpoint.json") == saved
