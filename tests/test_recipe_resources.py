"""Explicit LAMMPS threads preserve default identities and bind recovery."""

import json
import os

import pytest
from test_phase_4j159 import recipe

from island.workflows.recipe import digest, run_recipe
from island.workflows.recipe_config import PolymerRecipe, RecipeMD
from island.workflows.recipe_model import execution_binding


@pytest.mark.parametrize("threads", [True, 0, -1, 1.5, "4", None])
def test_invalid_threads_rejected(threads):
    with pytest.raises(ValueError, match="lammps_threads"):
        RecipeMD(lammps_threads=threads)


def test_default_serial_payload_and_execution_identity_are_preserved():
    raw = recipe()
    old = PolymerRecipe.from_dict(raw)
    raw["md"]["lammps_threads"] = 1
    explicit = PolymerRecipe.from_dict(raw)
    assert old.payload() == explicit.payload()
    assert "lammps_threads" not in explicit.payload()["md"]
    binding = execution_binding(old.forcefield, {"gaff2.json": "test"}, old.md)
    assert "lammps_threads" not in binding["numerics"]
    raw["md"]["lammps_threads"] = 2
    threaded = PolymerRecipe.from_dict(raw)
    assert threaded.payload()["md"]["lammps_threads"] == 2
    new = execution_binding(threaded.forcefield, {"gaff2.json": "test"}, threaded.md)
    assert new["numerics"]["lammps_threads"] == 2
    assert binding["identity_sha256"] != new["identity_sha256"]


@pytest.mark.skipif(
    not all(os.getenv(k) for k in ("ISLAND_ASSIGNMENT_LAMMPS", "ISLAND_PACKMOL")),
    reason="native engines with OPENMP are required",
)
def test_native_threaded_compression_and_recovery(tmp_path):
    engines = {
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        "packmol": os.environ["ISLAND_PACKMOL"],
    }
    raw = recipe()
    raw["md"]["lammps_threads"] = 2
    out = tmp_path / "threaded"
    result = run_recipe(raw, out, stop_after="compression", **engines)
    assert result["stage"] == "compression-0001"
    first = out / "compression-0001/checkpoint.json"
    saved = digest(first)
    result = run_recipe(raw, out, stop_after="npt", **engines)
    assert result["stage"] == "npt" and digest(first) == saved
    for name in ("nvt", "compression-0001", "compression-0002", "npt"):
        segment = out / name
        assert "set 2 OpenMP thread(s)" in (segment / "screen.log").read_text()
        assert (
            json.loads((segment / "resources.json").read_text())["lammps_threads"] == 2
        )
        assert (
            json.loads((segment / "periodic-geometry.json").read_text())["status"]
            == "passed"
        )
    raw["md"]["lammps_threads"] = 1
    with pytest.raises(ValueError, match="Recipe differs"):
        run_recipe(raw, out, stop_after="npt", **engines)
    assert digest(first) == saved
