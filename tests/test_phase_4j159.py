"""Compression input contracts, native mapping and stage continuation."""

import json
import os

import pytest

from island.workflows.recipe import digest, run_recipe
from island.workflows.recipe_compression import site_order
from island.workflows.recipe_config import PolymerRecipe


def recipe():
    return {
        "architecture": "homopolymer",
        "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 6},
        "chains": 2,
        "seed": 2026,
        "density_g_cm3": 0.15,
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "conformation": {"method": "graph_templates"},
        "packing": {"packmol_timeout_seconds": None},
        "compression": {"density_targets_g_cm3": [0.16, 0.17], "steps_per_stage": 20},
        "md": {
            "timestep_fs": 0.2,
            "nvt_steps": 40,
            "npt_steps": 20,
            "production_steps": 20,
            "segment_steps": 10,
            "sample_every": 20,
        },
    }


@pytest.mark.parametrize(
    "targets", [[0.16, 0.16], [0.2, 0.18], [0.15], [0.2, float("nan")], [True], []]
)
def test_invalid_compression_targets_are_rejected(targets):
    raw = recipe()
    raw["compression"]["density_targets_g_cm3"] = targets
    with pytest.raises(ValueError, match="density|targets"):
        PolymerRecipe.from_dict(raw)


def test_recipe_compression_roundtrip_and_pack_audit_requirement():
    raw = recipe()
    cfg = PolymerRecipe.from_dict(raw)
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()
    raw.pop("packing")
    with pytest.raises(ValueError, match="packing audit"):
        PolymerRecipe.from_dict(raw)
    raw.pop("compression")
    assert "compression" not in PolymerRecipe.from_dict(raw).payload()


def test_native_atom_permutation_retains_site_addresses():
    assert site_order({"1": [3], "2": [1], "3": [2]}, 3).tolist() == [2, 0, 1]
    with pytest.raises(ValueError, match="bijection"):
        site_order({"1": [3], "2": [1], "3": [1]}, 3)
    with pytest.raises(ValueError, match="one native atom"):
        site_order({"1": [1, 2], "2": []}, 2)


@pytest.mark.skipif(
    not all(os.getenv(k) for k in ("ISLAND_ASSIGNMENT_LAMMPS", "ISLAND_PACKMOL")),
    reason="native engine paths are required",
)
def test_native_compression_survives_pause_and_audits_an_endpoint(tmp_path):
    engines = {
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        "packmol": os.environ["ISLAND_PACKMOL"],
    }
    out = tmp_path / "trial"
    raw = recipe()
    assert (
        run_recipe(raw, out, stop_after="compression", **engines)["stage"]
        == "compression-0001"
    )
    first = out / "compression-0001/checkpoint.json"
    before = digest(first)
    result = run_recipe(raw, out, **engines)
    assert result["status"] == "completed"
    assert result["total_md_time_fs"] == pytest.approx(24.0)
    assert digest(first) == before
    second = out / "compression-0002"
    assert (
        json.loads((second / "compression.json").read_text())[
            "parent_checkpoint_sha256"
        ]
        == before
    )
    audit = json.loads((second / "periodic-geometry.json").read_text())
    assert audit["status"] == "passed" and audit["site_map_checked"]
    assert audit["density_g_cm3"] == pytest.approx(0.17, rel=1e-8)
    assert len(result["stages"]) == 5
    assert run_recipe(raw, out, **engines) == result
