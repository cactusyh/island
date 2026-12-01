"""Custom siloxane recipes bind exact precursor graphs and reaction witnesses."""

import json
from copy import deepcopy
from pathlib import Path

import pytest
from rdkit import Chem

from island.epoxy.chemistry import SILANE
from island.epoxy.precursors import graphs
from island.epoxy.siloxane_library import witnesses
from island.workflows.recipe_config import PolymerRecipe


def recipe():
    raw = json.loads(
        Path("examples/validation/silicone_hydrosilylation_pcff.json").read_text()
    )
    raw["components"][0]["count"] = 3
    raw["components"][0]["lengths"] = [2, 3, 4]
    raw["components"][0]["polymer"].pop("dp")
    raw["components"][1]["count"] = 2
    return PolymerRecipe.from_dict(raw)


def test_realized_lengths_and_functionality():
    cfg = recipe().cure_config()
    assert cfg.template == SILANE
    assert cfg.dgeba == 3 and cfg.silane == 2 and cfg.pacm == cfg.petmp == 0
    assert [r["metadata"]["dp"] for r in cfg.components[:3]] == [2, 3, 4]
    mols = graphs(cfg.components, SILANE)
    assert sum(len(SILANE.substrates(m)) for m in mols) == 6
    assert sum(len(SILANE.donors(m)) for m in mols) == 6
    models = witnesses(cfg.components)
    assert len(models) > 4
    assert all(Chem.GetFormalCharge(m) == 0 for _, m in models)
    for _, m in models:
        assert all(not a.GetNumRadicalElectrons() for a in m.GetAtoms())


def test_components_reject_changed_sites_and_graphs():
    parts = deepcopy(recipe().cure_config().components)
    parts[0]["vinyls"] += 1
    with pytest.raises(ValueError, match="counts changed"):
        graphs(parts, SILANE)
    parts = deepcopy(recipe().cure_config().components)
    parts[0]["molecule_json"] += " "
    with pytest.raises(ValueError, match="checksum"):
        graphs(parts, SILANE)
    with pytest.raises(ValueError, match="Too many"):
        witnesses(recipe().cure_config().components, limit=1)


def test_disconnected_winding_is_not_one_higher_dimensional_network():
    import numpy as np

    from island.epoxy.network import statistics

    mol = Chem.MolFromSmiles("C1CC1.C1CC1.C")
    for i, atom in enumerate(mol.GetAtoms()):
        atom.SetIntProp("monomer", i // 3)
    xyz = np.array(
        [[1, 1, 1], [4, 1, 1], [7, 1, 1], [2, 1, 2], [2, 4, 2], [2, 7, 2], [5, 5, 5]]
    )
    result = statistics(
        mol,
        xyz,
        np.array([10.0, 10.0, 10.0]),
        1,
        1,
        SILANE,
        initial_epoxides=1,
        initial_donor_h=1,
    )
    assert result["winding_rank"] == 2
    assert result["maximum_component_winding_rank"] == 1
    assert [r["winding_rank"] for r in result["connected_components"]] == [1, 1, 0]
    assert result["nonpercolating_mass_fraction"] == pytest.approx(1 / 7)


def test_custom_stencil_checkpoint_requires_event_receipt(tmp_path):
    from hashlib import sha256

    from island.epoxy.cure import _read_record

    raw = b'{"events": []}'
    (tmp_path / "record.json").write_bytes(raw)
    with pytest.raises(ValueError, match="event record"):
        _read_record(tmp_path, "emc-stencils")
    (tmp_path / "record.sha256").write_text(sha256(raw).hexdigest())
    assert _read_record(tmp_path, "emc-stencils") == raw
    (tmp_path / "record.json").write_bytes(b'{"events": [1]}')
    with pytest.raises(ValueError, match="event record"):
        _read_record(tmp_path, "emc-stencils")
