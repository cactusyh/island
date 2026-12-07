"""Recovery, bounded rollback and native fixed-prefix packing contracts."""

import json
import os
import shutil
import sys
from dataclasses import replace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from island.workflows import recipe_staged_packing as staged
from island.workflows.recipe import digest, run_recipe
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_packing import PackingGeometryError, RecipePacking


def recipe(**packing):
    return PolymerRecipe.from_dict(
        {
            "architecture": "molecule",
            "polymer": {"smiles": "C"},
            "chains": 3,
            "seed": 2026,
            "density_g_cm3": 0.001,
            "forcefield": {"name": "gaff2", "charge": "gasteiger"},
            "packing": {
                "strategy": "staged",
                "batch_chains": 1,
                "packmol_timeout_seconds": None,
                **packing,
            },
        }
    )


def builder(spec, work, *, conformer_seed, random_coordinates):
    mol = Chem.AddHs(Chem.MolFromSmiles("C"))
    assert AllChem.EmbedMolecule(mol, randomSeed=conformer_seed) == 0
    (work / "chain.json").write_text("{}")
    return mol


def placement(chains, prefix, box, seed, cfg, engine, work):
    xyz = np.concatenate(
        [
            m.GetConformer().GetPositions() + [5 + 10 * i, 5, 5]
            for i, m in enumerate(chains)
        ]
    )
    xyz[: len(prefix)] = prefix
    (work / "pack.in").write_text(str(seed))
    (work / "pack.log").write_text("Success!")
    (work / "packed.xyz").write_text(
        staged.xyz_text([a.GetSymbol() for m in chains for a in m.GetAtoms()], xyz)
    )
    return xyz


def test_defaults_preserve_historical_payload_and_staged_roundtrip():
    cfg = recipe()
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()
    old = RecipePacking().payload()
    assert set(old) == {
        "max_attempts",
        "packmol_timeout_seconds",
        "vdw_scale",
        "max_reported_contacts",
        "packmol_disable_movebad",
    }
    assert replace(cfg, packing=RecipePacking()).payload()["packing"] == old


@pytest.mark.parametrize(
    "options",
    [
        {"strategy": "other"},
        {"strategy": "staged", "batch_chains": True},
        {"strategy": "staged", "loops_per_batch": 0},
        {"strategy": "staged", "max_rollbacks": -1},
        {"strategy": "staged", "rollback_batches": 0},
        {"strategy": "staged", "boundary_margin_A": float("nan")},
        {"strategy": "staged", "boundary_margin_A": True},
        {"batch_chains": 2},
    ],
)
def test_invalid_settings(options):
    with pytest.raises(ValueError):
        RecipePacking(**options)


def test_interrupt_relocate_resume_keeps_prefix_and_completed_replay(
    tmp_path, monkeypatch
):
    calls = []

    def interrupt(*args):
        calls.append(len(args[0]))
        if len(calls) == 2:
            raise KeyboardInterrupt()
        return placement(*args)

    monkeypatch.setattr(staged, "place", interrupt)
    root = tmp_path / "state"
    cfg = recipe(max_attempts=2)
    with pytest.raises(KeyboardInterrupt):
        staged.prepare(cfg, root, sys.executable, chain_builder=builder)
    first = digest(root / "attempts/attempt-00000/checkpoint.json")
    moved = tmp_path / "moved"
    shutil.move(root, moved)
    staged.prepare(cfg, moved, sys.executable, chain_builder=builder)
    assert calls == [1, 2, 2, 3]
    assert digest(moved / "attempts/attempt-00000/checkpoint.json") == first
    result = staged.load(moved / "complete/staged-packing.json")
    assert result["active"][1]["parent_checkpoint_sha256"] == first
    assert result["active"][1]["rebuild_conformers"]
    before = digest(moved / "complete/checkpoint.json")
    staged.prepare(cfg, moved, sys.executable, chain_builder=builder)
    assert calls == [1, 2, 2, 3]
    assert digest(moved / "complete/checkpoint.json") == before


def test_retry_exhaustion_rolls_back_only_recent_batch_and_retains_evidence(
    tmp_path, monkeypatch
):
    calls = []

    def fail_once(*args):
        calls.append(len(args[0]))
        if len(calls) == 3:
            raise PackingGeometryError("controlled optimizer exhaustion")
        return placement(*args)

    monkeypatch.setattr(staged, "place", fail_once)
    staged.prepare(
        recipe(max_attempts=1, max_rollbacks=1),
        tmp_path,
        sys.executable,
        chain_builder=builder,
    )
    assert calls == [1, 2, 3, 2, 3]
    progress = staged.load(tmp_path / "progress.json")
    assert progress["rollbacks"] == [
        {"after_attempt": "attempt-00002", "removed": ["attempt-00001"]}
    ]
    assert [r["directory"] for r in progress["active"]] == [
        "attempt-00000",
        "attempt-00003",
        "attempt-00004",
    ]
    assert (tmp_path / "attempts/attempt-00001/coordinates.npz").exists()
    assert progress["attempts"][2]["category"] == "optimizer_iteration_budget"
    assert len({r["packing_seed"] for r in progress["attempts"]}) == 5
    staged.prepare(
        recipe(max_attempts=1, max_rollbacks=1),
        tmp_path,
        sys.executable,
        chain_builder=builder,
    )
    assert len(calls) == 5


def test_exhausted_budget_cannot_be_reset_by_restart(tmp_path, monkeypatch):
    calls = []

    def fail(*args):
        calls.append(1)
        raise PackingGeometryError("failed")

    monkeypatch.setattr(staged, "place", fail)
    for _ in range(2):
        with pytest.raises(PackingGeometryError, match="budget exhausted"):
            staged.prepare(
                recipe(max_attempts=2), tmp_path, sys.executable, chain_builder=builder
            )
    assert len(calls) == 2


def test_hard_kill_reservation_consumes_attempt_without_reusing_uncommitted_output(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(staged, "place", placement)
    cfg = recipe(max_attempts=2)
    staged.prepare(cfg, tmp_path, sys.executable, chain_builder=builder)
    # Simulate SIGKILL after reservation and native output, before commit.
    shutil.rmtree(tmp_path / "complete")
    for number in (1, 2):
        shutil.rmtree(tmp_path / f"attempts/attempt-{number:05d}")
        (tmp_path / f"attempts/attempt-{number:05d}.reserved.json").unlink()
    (tmp_path / "attempts/attempt-00000").rename(
        tmp_path / "attempts/.uncommitted-evidence"
    )
    staged.prepare(cfg, tmp_path, sys.executable, chain_builder=builder)
    history = staged.load(tmp_path / "complete/packing-attempts.json")
    assert history[0]["category"] == "uncommitted_interruption"
    assert history[1]["first_chain"] == 1
    assert (tmp_path / "attempts/.uncommitted-evidence/coordinates.npz").exists()


@pytest.mark.parametrize("defect", ["coordinates", "binding", "engine", "reservation"])
def test_changed_recovery_state_is_rejected(tmp_path, monkeypatch, defect):
    monkeypatch.setattr(staged, "place", placement)
    cfg = recipe()
    staged.prepare(cfg, tmp_path, sys.executable, chain_builder=builder)
    engine = sys.executable
    if defect == "coordinates":
        (tmp_path / "attempts/attempt-00000/coordinates.npz").write_bytes(b"changed")
    elif defect == "binding":
        cfg = replace(cfg, seed=2027)
    elif defect == "engine":
        engine = "/bin/true"
    else:
        (tmp_path / "attempts/attempt-00000.reserved.json").write_text("{}")
    with pytest.raises(ValueError, match="changed|differs"):
        staged.prepare(cfg, tmp_path, engine, chain_builder=builder)


def test_identity_error_is_terminal_and_preserved(tmp_path, monkeypatch):
    calls = []

    def fail(*args):
        calls.append(1)
        raise ValueError("PACKMOL changed fixed prefix coordinates")

    monkeypatch.setattr(staged, "place", fail)
    for _ in range(2):
        with pytest.raises(RuntimeError, match="packing_input_or_identity"):
            staged.prepare(recipe(), tmp_path, sys.executable, chain_builder=builder)
    assert len(calls) == 1
    assert (
        staged.load(tmp_path / "attempts/attempt-00000/result.json")["retryable"]
        is False
    )


@pytest.mark.skipif(
    not all(os.getenv(k) for k in ("ISLAND_PACKMOL", "ISLAND_ASSIGNMENT_LAMMPS")),
    reason="native engines required",
)
@pytest.mark.parametrize("seed", [2026, 2027])
@pytest.mark.parametrize("material", ["pe", "peg", "block"])
def test_native_public_staged_panel_and_relocation(tmp_path, material, seed):
    raw = {
        "architecture": "homopolymer",
        "polymer": {
            "repeat_units": {"A": "*CC*" if material == "pe" else "*CCO*"},
            "dp": 6,
        },
        "chains": 4,
        "seed": seed,
        "density_g_cm3": 0.10,
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "conformation": {"method": "graph_templates"},
        "packing": {
            "strategy": "staged",
            "batch_chains": 2,
            "max_attempts": 2,
            "max_rollbacks": 1,
            "packmol_timeout_seconds": None,
        },
    }
    if material == "block":
        raw["architecture"] = "block"
        raw["polymer"] = {
            "repeat_units": {"A": "*CC*", "B": "*CCO*"},
            "blocks": [["A", 3], ["B", 3]],
        }
    engines = {
        "packmol": os.environ["ISLAND_PACKMOL"],
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
    }
    run = tmp_path / "run"
    assert run_recipe(raw, run, stop_after="packing", **engines)["stage"] == "packing"
    audit = json.loads((run / "packing/periodic-geometry.json").read_text())
    assert audit["status"] == "passed"
    assert audit["density_g_cm3"] == pytest.approx(0.10)
    record = staged.load(run / "packing/staged-packing.json")
    assert len(record["active"]) == 2
    assert record["insertion_order"] == [1, 2, 3, 4]
    before = digest(run / "packing/checkpoint.json")
    moved = tmp_path / "relocated"
    shutil.move(run, moved)
    # Final packing checkpoint is self-contained; scratch state is dispensable.
    shutil.rmtree(moved / "packing-state")
    run_recipe(raw, moved, stop_after="packing", **engines)
    assert digest(moved / "packing/checkpoint.json") == before


@pytest.mark.parametrize("defect", ["prefix", "symbols", "count", "nonfinite"])
def test_native_output_validation_rejects_corruption(tmp_path, monkeypatch, defect):
    cfg = recipe().packing
    mol = builder(None, tmp_path, conformer_seed=2026, random_coordinates=False)
    prefix = mol.GetConformer().GetPositions() + 5
    xyz = np.concatenate([prefix, prefix + 10])
    symbols = [a.GetSymbol() for m in (mol, mol) for a in m.GetAtoms()]
    if defect == "prefix":
        xyz[0, 0] += 0.1
    elif defect == "symbols":
        symbols[0] = "N"
    elif defect == "nonfinite":
        xyz[-1, 0] = float("nan")
    block = staged.xyz_text(symbols, xyz)
    if defect == "count":
        block = "999\n" + block.split("\n", 1)[1]

    def invoke(*args, **kwargs):
        (tmp_path / "pack.log").write_text("Success!")
        (tmp_path / "packed.xyz").write_text(block)

    monkeypatch.setattr(staged, "invoke", invoke)
    with pytest.raises(ValueError, match="prefix|count/order|invalid coordinates"):
        staged.place(
            [mol, mol], prefix, np.full(3, 40.0), 2026, cfg, sys.executable, tmp_path
        )


def test_relative_field_directory_matches_public_saved_recipe(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(staged, "place", placement)
    cfg = recipe()
    cfg = replace(
        cfg,
        forcefield=replace(
            cfg.forcefield, name="pcff", charge=None, field_dir="./field-data"
        ),
    )
    root = tmp_path / "state"
    staged.prepare(cfg, root, sys.executable, chain_builder=builder)
    cfg = replace(
        cfg, forcefield=replace(cfg.forcefield, field_dir=str(tmp_path / "field-data"))
    )
    staged.prepare(cfg, root, sys.executable, chain_builder=builder)
    assert staged.load(root / "progress.json")["status"] == "completed"


def test_live_stage_is_visible_and_failed_time_survives_resume(tmp_path, monkeypatch):
    calls = []

    def interrupted(*args):
        current = staged.load(tmp_path / "current.json")
        assert current["stage"] == "placement"
        assert (tmp_path / current["work_directory"]).is_dir()
        calls.append(current["first_chain"])
        if len(calls) == 2:
            raise KeyboardInterrupt()
        return placement(*args)

    monkeypatch.setattr(staged, "place", interrupted)
    with pytest.raises(KeyboardInterrupt):
        staged.prepare(recipe(), tmp_path, sys.executable, chain_builder=builder)
    failed = tmp_path / "attempts/attempt-00001/result.json"
    measured = digest(failed)
    row = staged.load(failed)
    assert set(row["phase_seconds"]) == {"chain_preparation", "placement"}
    assert all(v >= 0 for v in row["phase_seconds"].values())
    assert sum(row["phase_seconds"].values()) <= row["seconds"]
    staged.prepare(recipe(), tmp_path, sys.executable, chain_builder=builder)
    assert digest(failed) == measured
    assert staged.load(tmp_path / "current.json")["status"] == "completed"
