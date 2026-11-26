"""Unified finite/reactive component graphs and reproducible material composition."""

import json
import os
from copy import deepcopy

import pytest

from island.epoxy.chemistry import epoxides, react
from island.epoxy.cure import mixture
from island.workflows.recipe import run_recipe
from island.workflows.recipe_config import PolymerRecipe


def reactive():
    return {
        "schema": 2,
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "density_g_cm3": 0.25,
        "seed": 173,
        "components": [
            {
                "name": "glycidyl-chain",
                "role": "epoxy",
                "count": 2,
                "polymer": {
                    "repeat_units": {"A": "*CC(OCC1CO1)*"},
                    "dp": 2,
                    "end_groups": ["*C", "*C"],
                },
            },
            {"name": "diamine", "role": "hardener", "smiles": "NCCN"},
        ],
        "reaction": {
            "template": "epoxy_amine",
            "pre_steps": 20,
            "batch_steps": 20,
            "post_steps": 20,
            "max_idle": 2,
            "cutoff": 5,
            "target": 0.25,
            "batch_size": 1,
        },
        "md": {
            "nvt_steps": 20,
            "npt_steps": 20,
            "production_steps": 20,
            "sample_every": 10,
            "segment_steps": 20,
        },
    }


def test_realization_and_functional_equivalents():
    raw = reactive()
    before = deepcopy(raw)
    first = PolymerRecipe.from_dict(raw)
    assert raw == before
    assert PolymerRecipe.from_dict(raw) == first
    assert PolymerRecipe.from_dict(first.payload()) == first
    report = first.material
    assert report["functional_groups"]["epoxides"] == 4
    assert report["functional_groups"]["donor_hydrogens"] == 4
    assert report["functional_groups"]["donor_to_epoxide_ratio"] == 1
    assert report["polymer_chains"]["dispersity"] == pytest.approx(1)
    assert len({r["seed"] for r in report["realized"]}) == 3
    parts, mol = mixture(first.cure_config())
    assert [m.GetNumAtoms() for m in parts] == [r["atoms"] for r in report["realized"]]
    assert len(epoxides(mol)) == 4


def test_block_branch_stereo_and_lengths_share_finite_graphs():
    raw = reactive()
    raw["components"] = [
        {
            "name": "block",
            "architecture": "block",
            "role": "epoxy",
            "polymer": {
                "repeat_units": {"A": "*CC(OCC1CO1)*", "B": "*C[C@H](C)*"},
                "blocks": [["A", 2], ["B", 2]],
                "end_groups": ["*C", "*C"],
            },
        },
        {
            "name": "branch",
            "architecture": "branched",
            "role": "epoxy",
            "polymer": {
                "repeat_units": {"A": "*CC*"},
                "dp": 4,
                "end_groups": ["*C", "*C"],
                "branches": [{"anchor_site": 4, "psmiles": "*OCC1CO1"}],
            },
        },
        {"name": "donor", "role": "hardener", "smiles": "NCCN"},
    ]
    cured = PolymerRecipe.from_dict(raw)
    raw.pop("reaction")
    finite = PolymerRecipe.from_dict(raw)
    assert [r["graph_sha256"] for r in cured.material["realized"]] == [
        r["graph_sha256"] for r in finite.material["realized"]
    ]
    assert "@" in cured.material["realized"][0]["smiles"]
    assert cured.material["functional_groups"]["epoxides"] == 3


def test_realized_distribution_mass_and_sequence():
    raw = reactive()
    raw["components"][0].update(count=4, lengths=[2, 3, 4, 5])
    raw["components"][0]["polymer"].pop("dp")
    r = PolymerRecipe.from_dict(raw).material
    masses = [x["mass_g_mol"] for x in r["realized"] if x["role"] == "epoxy"]
    assert r["polymer_chains"]["Mn_g_mol"] == pytest.approx(sum(masses) / 4)
    assert r["polymer_chains"]["Mw_g_mol"] == pytest.approx(
        sum(x * x for x in masses) / sum(masses)
    )
    assert r["functional_groups"]["epoxides"] == 14
    assert r["functional_groups"]["stoichiometric_conversion_ceiling"] == pytest.approx(
        4 / 14
    )


@pytest.mark.parametrize(
    "change",
    ["caps", "role", "ambiguous", "counts", "template", "radical", "custom_pcff"],
)
def test_bad_material_rejected(change):
    raw = reactive()
    if change == "caps":
        raw["components"][0]["polymer"].pop("end_groups")
    elif change == "role":
        raw["components"][0]["role"] = "inert"
    elif change == "ambiguous":
        raw["components"][0]["smiles"] = "CC"
    elif change == "counts":
        raw["reaction"]["dgeba"] = 20
    elif change == "template":
        raw["reaction"]["template"] = "arbitrary"
    elif change == "radical":
        raw["components"][1]["smiles"] = "[NH]CCN"
    elif change == "custom_pcff":
        raw["forcefield"] = {"name": "pcff", "profile": "pcff-polymer-v2"}
    with pytest.raises(ValueError):
        PolymerRecipe.from_dict(raw)


def test_reference_pcff_uses_same_public_input():
    from island.epoxy.chemistry import DGEBA, PACM

    raw = reactive()
    raw["forcefield"] = {"name": "pcff", "profile": "pcff-polymer-v2"}
    raw["components"] = [
        {"name": "resin", "role": "epoxy", "smiles": DGEBA, "count": 2},
        {"name": "hardener", "role": "hardener", "smiles": PACM, "count": 1},
    ]
    r = PolymerRecipe.from_dict(raw)
    assert r.cure_config().components is None
    assert (r.cure_config().dgeba, r.cure_config().pacm) == (2, 1)


def native():
    return {
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        "packmol": os.environ["ISLAND_PACKMOL"],
    }


def test_real_reactive_polymer_recipe_and_resume(tmp_path):
    raw = reactive()
    result = run_recipe(raw, tmp_path / "network", **native())
    assert result["status"] == "completed"
    root = tmp_path / "network"
    report = json.loads((root / "material/composition.json").read_text())
    sites = json.loads((root / "assignment/site-map.json").read_text())
    assert [r["site_id"] for r in sites] == list(range(1, len(sites) + 1))
    assert len(sites) == sum(r["atoms"] for r in report["realized"])
    record = json.loads(max((root / "cure").glob("stage-*/record.json")).read_text())
    assert record["statistics"]["reacted_epoxides"] >= 1
    assert run_recipe(raw, root, **native()) == result
    saved = root / "cure/site-map.json"
    saved.write_text("[]")
    with pytest.raises(ValueError, match="site map"):
        run_recipe(raw, root, **native())


def test_real_finite_polymer_molecule_blend(tmp_path):
    raw = reactive()
    raw.pop("reaction")
    raw["components"] = [
        {
            "name": "PE",
            "count": 2,
            "polymer": {
                "repeat_units": {"A": "*CC*"},
                "dp": 3,
                "end_groups": [None, None],
            },
        },
        {"name": "alcohol", "smiles": "CCO", "count": 2},
    ]
    result = run_recipe(raw, tmp_path / "blend", **native())
    assert result["status"] == "completed"
    chains = json.loads((tmp_path / "blend/packing/chains.json").read_text())
    assert [c["dp"] for c in chains] == [3, 3, None, None]


def test_tampered_realization_and_execution_rejected():
    payload = PolymerRecipe.from_dict(reactive()).payload()
    payload["material"]["functional_groups"]["epoxides"] = 999
    with pytest.raises(ValueError, match="realization"):
        PolymerRecipe.from_dict(payload)
    payload = PolymerRecipe.from_dict(reactive()).payload()
    payload["cure"]["target"] = 0.9
    with pytest.raises(ValueError, match="execution"):
        PolymerRecipe.from_dict(payload)


def test_ambifunctional_precursor_internal_reaction():
    import numpy as np

    from island.epoxy.network import statistics

    raw = reactive()
    raw["components"] = [
        {"name": "amino-epoxy", "role": "reactive", "smiles": "NCCCCOCC1CO1"}
    ]
    r = PolymerRecipe.from_dict(raw)
    cfg = r.cure_config()
    _, mol = mixture(cfg)
    c, o = next(iter(epoxides(mol).items()))
    donor, hs = next((n, hs) for n, hs in cfg.template.donors(mol).items() if hs)
    product = react(mol, [cfg.template.event_type(c, o, donor, hs[0])], cfg.template)
    stat = statistics(
        product,
        product.GetConformer().GetPositions(),
        np.ones(3) * 40,
        1,
        1,
        initial_epoxides=1,
        initial_donor_h=2,
    )
    assert stat["epoxy_conversion"] == 1
    assert (
        stat["crosslinks"] == 0
    )  # internal ring closure is a reaction, not an intermolecular edge


def test_reference_atom_mapping_with_reordered_components():
    from island.epoxy.chemistry import DGEBA, PACM
    from island.epoxy.precursors import reference_site_map

    raw = reactive()
    raw["forcefield"] = {"name": "pcff", "profile": "pcff-polymer-v2"}
    raw["components"] = [
        {"name": "hardener-first", "role": "hardener", "smiles": PACM},
        {"name": "resin-last", "role": "epoxy", "count": 2, "smiles": DGEBA},
    ]
    r = PolymerRecipe.from_dict(raw)
    rows = reference_site_map(r.cure_config(), r.material["realized"])
    assert rows[0]["component"] == "resin-last"
    assert rows[-1]["component"] == "hardener-first"
    assert [r["site_id"] for r in rows] == list(range(1, len(rows) + 1))
    for index, component in enumerate(r.material["realized"], 1):
        assert sorted(
            r["precursor_site_id"] for r in rows if r["precursor"] == index
        ) == list(range(1, component["atoms"] + 1))


def test_normalized_components_cannot_bypass_pcff_reaction_library_gate():
    payload = PolymerRecipe.from_dict(reactive()).payload()
    payload.pop("material")
    payload["forcefield"] = {"name": "pcff", "profile": "pcff-polymer-v2"}
    with pytest.raises(ValueError, match="Custom reaction monomers"):
        PolymerRecipe.from_dict(payload)
