"""Packing forks must preserve evidence and reject incompatible or corrupt input."""

import copy
import json
import os

import pytest
from test_phase_4j159 import recipe

from island.workflows.recipe import checkpoint, digest, run_recipe
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_reuse import reuse_packing


@pytest.mark.parametrize("escape", [False, True])
def test_incomplete_or_external_checkpoint_is_rejected(tmp_path, escape):
    source = tmp_path / "source"
    packed = source / "packing"
    packed.mkdir(parents=True)
    raw = recipe()
    (source / "recipe.json").write_text(
        json.dumps(PolymerRecipe.from_dict(raw).payload())
    )
    files = {}
    if escape:
        for name in (
            "molecule.json",
            "coordinates.npz",
            "site-map.json",
            "periodic-geometry.json",
        ):
            (packed / name).write_text("placeholder")
            files[name] = digest(packed / name)
        files["../recipe.json"] = digest(source / "recipe.json")
    (packed / "checkpoint.json").write_text(json.dumps(files))
    target = tmp_path / "target"
    with pytest.raises(ValueError, match="Invalid packing|lacks audited"):
        reuse_packing(source, target, raw)
    assert not target.exists()


@pytest.mark.skipif(
    not all(os.getenv(k) for k in ("ISLAND_ASSIGNMENT_LAMMPS", "ISLAND_PACKMOL")),
    reason="native engine paths are required",
)
def test_verified_fork_and_rejections(tmp_path):
    engines = {
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        "packmol": os.environ["ISLAND_PACKMOL"],
    }
    raw = recipe()
    source = tmp_path / "original"
    run_recipe(raw, source, stop_after="packing", **engines)
    before = digest(source / "packing/checkpoint.json")
    modified = copy.deepcopy(raw)
    modified["md"]["nvt_steps"] = 60
    out = tmp_path / "fork"
    assert reuse_packing(source, out, modified)["status"] == "passed"
    assert digest(source / "packing/checkpoint.json") == before
    files = json.loads((source / "packing/checkpoint.json").read_text())
    assert all(digest(out / "packing" / name) == sha for name, sha in files.items())
    proof = json.loads((out / "packing/reuse/1/provenance.json").read_text())
    assert proof["source_checkpoint_sha256"] == before
    with checkpoint(out, "packing") as (_, exists):
        assert exists
    assert (
        run_recipe(modified, out, stop_after="compression", **engines)["stage"]
        == "compression-0001"
    )
    for key, value in (
        ("chains", 3),
        ("seed", 77),
        ("density_g_cm3", 0.14),
        ("forcefield", {"name": "gaff", "charge": "gasteiger"}),
    ):
        bad = {**raw, key: value}
        with pytest.raises(ValueError, match="only MD"):
            reuse_packing(source, tmp_path / "bad", bad)
        assert not (tmp_path / "bad").exists()
    with pytest.raises(FileExistsError):
        reuse_packing(source, out, modified)
    # A second fork retains the complete chain of origin records.
    reuse_packing(out, tmp_path / "second", modified)
    assert (tmp_path / "second/packing/reuse/2/provenance.json").is_file()
    (source / "packing/site-map.json").write_text("[]")
    with pytest.raises(ValueError, match="checkpoint changed"):
        reuse_packing(source, tmp_path / "corrupt", raw)
    assert not (tmp_path / "corrupt").exists()
