"""Independent explicit-image oracle, finite-chain exclusions and packing guards."""

import itertools
from collections import Counter
from copy import deepcopy

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from island.conformations.periodic_geometry import audit_periodic_geometry
from island.workflows.recipe_config import PolymerRecipe


def oracle(mol, xyz, box, scale=0.6):
    # Deliberately enumerate translated finite molecules; do not wrap atoms,
    # use a grid, minimum-image arithmetic, or implementation exclusions.
    distances = Chem.GetDistanceMatrix(mol)
    groups = Chem.GetMolFrags(mol)
    owner = {i: k for k, group in enumerate(groups) for i in group}
    radii = np.array(
        [Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()]
    )
    limit = np.ceil((np.ptp(xyz, axis=0) + 2 * max(radii) * scale) / box).astype(int)
    translations = np.array(list(itertools.product(*(range(-v, v + 1) for v in limit))))
    counts = Counter({"intramolecular": 0, "self_image": 0, "intermolecular": 0})
    witnesses = set()
    for i in range(len(xyz)):
        for j in range(i, len(xyz)):
            delta = xyz[j] + translations * box - xyz[i]
            for t in translations[
                np.linalg.norm(delta, axis=1) < scale * (radii[i] + radii[j])
            ]:
                image = tuple(t)
                if i == j and image <= (0, 0, 0):
                    continue
                if owner[i] == owner[j] and image == (0, 0, 0) and distances[i, j] <= 2:
                    continue
                kind = (
                    "intermolecular"
                    if owner[i] != owner[j]
                    else "intramolecular"
                    if image == (0, 0, 0)
                    else "self_image"
                )
                counts[kind] += 1
                witnesses.add((i + 1, j + 1, image, kind))
    return dict(counts), witnesses


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("lengths", [(2.5, 3.2, 4.1), (5.0, 7.0, 8.0)])
def test_grid_matches_all_pairs_and_explicit_images(seed, lengths):
    mol = Chem.AddHs(Chem.MolFromSmiles("CC.O"))
    rng = np.random.default_rng(seed)
    box = np.array(lengths)
    xyz = rng.uniform(-2, 2, (mol.GetNumAtoms(), 3)) * box
    expected, witnesses = oracle(mol, xyz, box)
    report = audit_periodic_geometry(mol, xyz, box, max_reported_contacts=10000)
    assert report["contact_counts"] == expected
    assert {
        (r["sites"][0], r["sites"][1], tuple(r["image_j"]), r["kind"])
        for r in report["contacts"]
    } == witnesses


def test_bonded_neighbor_other_image_is_not_excluded():
    mol = Chem.MolFromSmiles("[H][H]")
    report = audit_periodic_geometry(mol, [[0, 0, 0], [0.74, 0, 0]], [1.6, 10, 10])
    assert report["contact_counts"] == {
        "intramolecular": 0,
        "self_image": 1,
        "intermolecular": 0,
    }
    assert report["contacts"][0]["image_j"] == [-1, 0, 0]
    assert report["invalid_bond_count"] == 0


def test_atom_can_clash_with_its_own_periodic_image():
    report = audit_periodic_geometry(
        Chem.MolFromSmiles("[He]"), [[0, 0, 0]], [1.5, 10, 10]
    )
    assert report["contact_counts"]["self_image"] == 1
    assert report["contacts"][0]["sites"] == [1, 1]


def test_wrapped_and_unwrapped_finite_chain_agree():
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCCC"))
    assert AllChem.EmbedMolecule(mol, randomSeed=71) == 0
    original = mol.GetConformer().GetPositions().copy()
    xyz = original + [51, -73, 29]
    box = np.array([8.0, 9.0, 10.0])
    a = audit_periodic_geometry(mol, xyz, box)
    b = audit_periodic_geometry(mol, xyz % box, box, coordinate_mode="wrapped")
    assert a["contact_counts"] == b["contact_counts"]
    assert a["status"] == b["status"]
    assert np.allclose(a["bond_length_ratio_range"], b["bond_length_ratio_range"])
    assert np.array_equal(mol.GetConformer().GetPositions(), original)


def test_density_map_and_contact_reporting_are_not_silently_relaxed():
    mol = Chem.MolFromSmiles("[He].[He]")
    xyz = [[0, 0, 0], [0.1, 0, 0]]
    mapping = [{"site_id": i + 1, "chain": i + 1, "chain_site_id": 1} for i in range(2)]
    r = audit_periodic_geometry(
        mol,
        xyz,
        [10, 10, 10],
        site_map=mapping,
        expected_density=1,
        max_reported_contacts=0,
    )
    assert r["status"] == "failed" and "density_mismatch" in r["reasons"]
    assert r["contact_counts"]["intermolecular"] == 1 and r["contacts_truncated"]
    assert r["contacts"] == [] and r["site_map_checked"]
    mapping[1]["chain"] = 1
    with pytest.raises(ValueError, match="components"):
        audit_periodic_geometry(mol, xyz, [10, 10, 10], site_map=mapping)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"box": [0, 10, 10]},
        {"box": np.eye(3)},
        {"xyz": [[float("nan"), 0, 0]]},
        {"coordinate_mode": "guess"},
        {"vdw_scale": True},
        {"max_reported_contacts": -1},
    ],
)
def test_invalid_inputs_fail_explicitly(kwargs):
    args = {
        "mol": Chem.MolFromSmiles("[He]"),
        "xyz": [[0, 0, 0]],
        "box": [10, 10, 10],
        **kwargs,
    }
    with pytest.raises(ValueError):
        audit_periodic_geometry(**args)


def test_recipe_defaults_remain_legacy_and_opt_in_settings_roundtrip():
    raw = {
        "architecture": "homopolymer",
        "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 4},
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
    }
    assert "packing" not in PolymerRecipe.from_dict(raw).payload()
    raw["packing"] = {"max_attempts": 2, "packmol_timeout_seconds": 20}
    cfg = PolymerRecipe.from_dict(raw)
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()
    changed = deepcopy(raw)
    changed["packing"]["max_attempts"] = True
    with pytest.raises(ValueError):
        PolymerRecipe.from_dict(changed)

    raw["packing"]["packmol_timeout_seconds"] = None
    uncapped = PolymerRecipe.from_dict(raw)
    assert uncapped.payload()["packing"]["packmol_timeout_seconds"] is None
    assert PolymerRecipe.from_dict(uncapped.payload()).packing == uncapped.packing


def test_winding_cycle_and_half_box_bond_are_not_guessed():
    ring = Chem.MolFromSmiles("[C]1[C][C][C]1")
    with pytest.raises(ValueError, match="winding"):
        audit_periodic_geometry(
            ring,
            [[0, 0, 0], [2, 0, 0], [4, 0, 0], [6, 0, 0]],
            [8, 10, 10],
            coordinate_mode="wrapped",
        )
    with pytest.raises(ValueError, match="half-box"):
        audit_periodic_geometry(
            Chem.MolFromSmiles("[H][H]"),
            [[0, 0, 0], [1, 0, 0]],
            [2, 10, 10],
            coordinate_mode="wrapped",
        )


def test_valid_molecule_passes_and_mirror_fails():
    from island.conformations.graph_templates import grow_graph

    mol, _ = grow_graph(Chem.AddHs(Chem.MolFromSmiles("C[C@H](F)CC")))
    xyz = mol.GetConformer().GetPositions().copy()
    report = audit_periodic_geometry(mol, xyz, [40, 40, 40])
    assert report["status"] == "passed"
    xyz[:, 0] *= -1
    report = audit_periodic_geometry(mol, xyz, [40, 40, 40])
    assert report["status"] == "failed" and any(
        "stereochemistry" in r for r in report["reasons"]
    )


def test_packmol_success_does_not_bypass_geometry_acceptance(tmp_path, monkeypatch):
    import json

    from island.epoxy import dynamics
    from island.workflows.recipe_chains import pack_chains
    from island.workflows.recipe_packing import PackingGeometryError

    raw = {
        "architecture": "homopolymer",
        "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 2},
        "chains": 2,
        "density_g_cm3": 0.1,
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "conformation": {"method": "graph_templates"},
        "packing": {"max_attempts": 2, "packmol_timeout_seconds": None},
    }

    def false_success(chains, counts, density, seed, executable, out, **kwargs):
        assert kwargs["timeout"] is None
        (out / "pack.log").write_text("Success!")
        xyz = np.concatenate([chains[0].GetConformer().GetPositions()] * 2)
        mass = sum(a.GetMass() for m in chains for a in m.GetAtoms())
        box = np.full(3, (mass / (0.602214076 * density)) ** (1 / 3))
        return xyz, box

    monkeypatch.setattr(dynamics, "pack", false_success)
    with pytest.raises(PackingGeometryError):
        pack_chains(PolymerRecipe.from_dict(raw), tmp_path, "packmol")
    attempts = json.loads((tmp_path / "packing-attempts.json").read_text())
    assert len(attempts) == 2 and all(
        a["category"] == "geometry_conflict" for a in attempts
    )
    for row in attempts:
        r = json.loads(
            (tmp_path / row["directory"] / "periodic-geometry.json").read_text()
        )
        assert r["contact_counts"]["intermolecular"] > 0
    assert not (tmp_path / "coordinates.npz").exists()


def test_impossible_rigid_fit_retries_without_starting_packmol(tmp_path):
    import json

    from island.epoxy.dynamics import RigidPackingError
    from island.workflows.recipe_chains import pack_chains

    cfg = PolymerRecipe.from_dict(
        {
            "architecture": "molecule",
            "polymer": {"smiles": "CC"},
            "forcefield": {"name": "gaff2", "charge": "gasteiger"},
            "packing": {"max_attempts": 2, "packmol_timeout_seconds": None},
        }
    )

    def stretched(_cfg, out, **_kwargs):
        mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
        xyz = Chem.Conformer(mol.GetNumAtoms())
        xyz.SetAtomPosition(1, (40, 0, 0))
        mol.AddConformer(xyz)
        (out / "chain.json").write_text("{}")
        return mol

    with pytest.raises(RigidPackingError, match="box diagonal"):
        pack_chains(cfg, tmp_path, "/nonexistent/packmol", chain_builder=stretched)
    attempts = json.loads((tmp_path / "packing-attempts.json").read_text())
    assert len(attempts) == 2
    assert attempts[0]["conformer_seeds"] != attempts[1]["conformer_seeds"]
    for row in attempts:
        stage = tmp_path / row["directory"]
        assert row["category"] == "rigid_box_infeasible"
        assert row["packmol_seconds"] == 0
        assert not (stage / "pack.log").exists()
        assert (stage / "pack.in").exists()
        (witness,) = json.loads((stage / "rigid-fit.json").read_text())
        assert witness["distance_A"] == 40 > witness["box_diagonal_A"]


def test_packing_timeout_terminates_process_group(tmp_path):
    import subprocess
    import sys
    import time
    from pathlib import Path

    from island.epoxy.dynamics import invoke

    code = "import subprocess,sys,time; p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(30)']); print(p.pid,flush=True); time.sleep(30)"
    with pytest.raises(subprocess.TimeoutExpired):
        invoke(sys.executable, ["-c", code], tmp_path, "timeout.log", timeout=0.5)
    pid = int((tmp_path / "timeout.log").read_text().strip())
    for _ in range(20):
        path = Path(f"/proc/{pid}/stat")
        if not path.exists() or path.read_text().split()[2] == "Z":
            break
        time.sleep(0.05)
    else:
        pytest.fail("PACKMOL descendant remained running after timeout")
