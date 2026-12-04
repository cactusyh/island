"""Graph-preserving, bounded finite-polymer growth and recipe provenance."""

from dataclasses import replace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from island.conformations.graph_templates import (
    GraphTemplateSettings,
    NeighborGrid,
    exclusions,
    grow_graph,
    validate_geometry,
)
from island.exceptions import ForceFieldError
from island.forcefields.assignment_core.schema import Branch, PolymerSpec
from island.forcefields.assignment_core.topology import molecule, normalize
from island.workflows.recipe import _build_chain
from island.workflows.recipe_config import PolymerRecipe


def recipe():
    return {
        "architecture": "homopolymer",
        "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 4, "end_groups": ["*C", "*O"]},
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
    }


def identity(mol):
    copy = Chem.Mol(mol)
    copy.RemoveAllConformers()
    return Chem.MolsToJSON([copy])


@pytest.mark.parametrize(
    "smiles",
    [
        "CCCCCCCC",
        "COCCOCCOC",
        "CC(C)(CC)CCC",
        "C[C@H](F)C[C@@H](O)CC",
        "C/C=C/CC",
        r"C/C=C\CC",
        "CO[Si](C)(C)O[Si](C)(C)OC",
        "CC(=O)NCCC(=O)NCC",
        "FC(F)(F)OC(F)(F)OC(F)(F)F",
        "CCc1ccc(OCC)cc1",
    ],
)
def test_graph_and_stereo_survive_local_growth(smiles):
    source = Chem.AddHs(Chem.MolFromSmiles(smiles))
    before = identity(source)
    result, record = grow_graph(source)
    assert identity(source) == before == identity(result)
    assert source.GetNumConformers() == 0 and result.GetNumConformers() == 1
    xyz = result.GetConformer().GetPositions()
    assert validate_geometry(source, xyz, 0.6)["clashes"] == 0
    # Independent all-pairs steric oracle, distinct from the spatial grid.
    excluded = exclusions(source)
    radii = [
        Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum()) for a in source.GetAtoms()
    ]
    for i in range(len(xyz)):
        for j in range(i):
            if j not in excluded[i]:
                assert np.linalg.norm(xyz[i] - xyz[j]) >= 0.6 * (radii[i] + radii[j])
    assert record["simulation_forcefield_assigned"] is False


def test_grid_matches_pairwise_oracle_and_removal():
    rng = np.random.default_rng(71)
    xyz = rng.normal(size=(80, 3)) * 5
    radii = rng.uniform(1, 2, len(xyz))
    grid = NeighborGrid(radii, 0.6)
    excluded = [{i} for i in range(len(xyz))]
    for i in range(40):
        grid.add([i], [xyz[i]])
    grid.remove(range(0, 40, 2))
    for i in range(40, 80):
        expected = any(
            np.linalg.norm(xyz[i] - xyz[j]) < 0.6 * (radii[i] + radii[j])
            for j in range(1, 40, 2)
        )
        assert grid.clashes([i], [xyz[i]], excluded) == expected


def test_reproducible_seed_and_local_only_embedding(monkeypatch):
    source = molecule(
        normalize(PolymerSpec((("A", "*CCO*"),), 15, end_groups=("*C", "*O")))
    )
    sizes = []
    original = AllChem.EmbedMolecule

    def observed(mol, *args, **kwargs):
        sizes.append(mol.GetNumAtoms())
        return original(mol, *args, **kwargs)

    monkeypatch.setattr(AllChem, "EmbedMolecule", observed)
    a, ra = grow_graph(source, seed=17)
    b, rb = grow_graph(source, seed=17)
    c, _ = grow_graph(source, seed=19)
    assert np.array_equal(
        a.GetConformer().GetPositions(), b.GetConformer().GetPositions()
    )
    assert not np.array_equal(
        a.GetConformer().GetPositions(), c.GetConformer().GetPositions()
    )
    assert max(sizes) < source.GetNumAtoms()
    assert ra["unique_templates"] < ra["fragments"]
    assert ra["rollbacks"] == rb["rollbacks"]


def test_branch_graph_and_explicit_caps():
    spec = PolymerSpec(
        (("A", "*CC*"),),
        6,
        end_groups=("*O", "*N"),
        branches=(Branch(4, "*COCC"), Branch(8, "*Cc1ccccc1")),
    )
    source = molecule(normalize(spec))
    result, _ = grow_graph(source)
    assert identity(source) == identity(result)


def test_explicit_multiple_centers_and_mixed_sequence():
    # Source indices include the two attachment dummy atoms.
    spec = PolymerSpec(
        (("A", "*C[C@H](F)[C@@H](Cl)C*"), ("B", "*C[C@H](O)[C@@H](Br)C*")),
        2,
        sequence=("A", "B"),
        stereo_assignments=((0, 2, "R"), (0, 4, "S"), (1, 2, "S"), (1, 4, "R")),
    )
    mol = molecule(normalize(spec))
    labels = [a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")]
    assert labels == ["R", "S", "S", "R"]
    result, _ = grow_graph(mol)
    assert identity(result) == identity(mol)
    with pytest.raises(ValueError):
        replace(spec, tacticity="isotactic")
    with pytest.raises(ValueError):
        replace(spec, stereo_assignments=((0, 2, "R"), (0, 2, "S")))


def test_recipe_settings_roundtrip_and_legacy_payload(tmp_path):
    old = PolymerRecipe.from_dict(recipe())
    assert "conformation" not in old.payload()
    data = recipe()
    data["conformation"] = {"method": "graph_templates"}
    cfg = PolymerRecipe.from_dict(data)
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()
    output = _build_chain(cfg, tmp_path)
    assert output.GetNumConformers() == 1
    import json

    record = json.loads((tmp_path / "conformation.json").read_text())
    assert record["method"] == "graph_templates" and record["status"] == "completed"
    assert identity(output) == identity(molecule(normalize(cfg.polymer_spec())))


@pytest.mark.parametrize(
    "settings",
    [
        {"max_rollbacks": -1},
        {"vdw_scale": float("nan")},
        {"attempts_per_fragment": True},
        {"max_fragment_atoms": 0},
        {"local_relaxation": "gaff"},
    ],
)
def test_settings_reject_unbounded_or_ambiguous_values(settings):
    with pytest.raises(ValueError):
        GraphTemplateSettings(**settings)


def test_unsupported_inputs_and_rigid_size_limit():
    with pytest.raises(ValueError, match="explicit-H"):
        grow_graph(Chem.MolFromSmiles("CC"))
    with pytest.raises(ValueError, match="connected"):
        grow_graph(Chem.AddHs(Chem.MolFromSmiles("CC.O")))
    with pytest.raises(ValueError, match="exceeds"):
        grow_graph(
            Chem.AddHs(Chem.MolFromSmiles("c1ccccc1")),
            settings=GraphTemplateSettings(max_fragment_atoms=5),
        )


def test_recipe_auto_is_explicit_and_records_selection(tmp_path):
    data = recipe()
    data["conformation"] = {"method": "auto", "auto_atom_threshold": 1}
    cfg = PolymerRecipe.from_dict(data)
    _build_chain(cfg, tmp_path)
    import json

    r = json.loads((tmp_path / "conformation.json").read_text())
    assert r["requested"]["method"] == "auto" and r["method"] == "graph_templates"


@pytest.mark.parametrize(
    "architecture,branches",
    [
        (
            "star",
            [{"anchor_repeat": 2, "anchor_atom": 1, "psmiles": "*CCOCC", "count": 2}],
        ),
        (
            "comb",
            [
                {"anchor_repeat": i, "anchor_atom": 1, "psmiles": "*CCOCC"}
                for i in (1, 3, 5)
            ],
        ),
    ],
)
def test_star_comb_and_repeat_relative_anchors(tmp_path, architecture, branches):
    data = recipe()
    data.update(architecture=architecture, conformation={"method": "graph_templates"})
    data["polymer"].update(dp=8, branches=branches)
    cfg = PolymerRecipe.from_dict(data)
    spec = cfg.polymer_spec()
    graph = molecule(normalize(spec))
    output = _build_chain(cfg, tmp_path)
    assert identity(output) == identity(graph)
    assert sum(b.count for b in spec.branches) == sum(
        b.get("count", 1) for b in branches
    )
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()


def test_local_uff_is_geometry_only_and_reports_status():
    m = Chem.AddHs(Chem.MolFromSmiles("CCOCC"))
    result, record = grow_graph(
        m, settings=GraphTemplateSettings(local_relaxation="uff")
    )
    assert identity(result) == identity(m)
    assert record["geometry_forcefield"].startswith("UFF")
    assert not record["simulation_forcefield_assigned"]
    assert all(r["uff_status"] in (0, 1) for r in record["templates"])


def test_geometry_checker_rejects_mirror_and_overlap():
    m = Chem.AddHs(Chem.MolFromSmiles("C[C@H](F)CC"))
    result, _ = grow_graph(m)
    xyz = result.GetConformer().GetPositions()
    mirror = xyz.copy()
    mirror[:, 0] *= -1
    with pytest.raises(ForceFieldError, match="stereochemistry"):
        validate_geometry(m, mirror, 0.6)
    overlap = xyz.copy()
    overlap[0] = overlap[-1]
    with pytest.raises((ValueError, ForceFieldError)):
        validate_geometry(m, overlap, 0.6)


def test_failure_record_and_schema2_geometry_settings(tmp_path):
    data = recipe()
    data["conformation"] = {
        "method": "graph_templates",
        "settings": {"max_fragment_atoms": 1},
    }
    cfg = PolymerRecipe.from_dict(data)
    with pytest.raises(ValueError, match="exceeds"):
        _build_chain(cfg, tmp_path)
    import json

    assert (
        json.loads((tmp_path / "conformation.json").read_text())["status"] == "failed"
    )
    data = {
        "schema": 2,
        "components": [{"name": "PE", "count": 1, "polymer": recipe()["polymer"]}],
        "forcefield": recipe()["forcefield"],
        "conformation": {"method": "graph_templates"},
    }
    parsed = PolymerRecipe.from_dict(data)
    assert parsed.conformation.method == "graph_templates"
    assert PolymerRecipe.from_dict(parsed.payload()).payload() == parsed.payload()


def test_graph_only_never_requests_2d_or_3d(monkeypatch):
    from rdkit.Chem import rdDepictor

    def forbidden(*args, **kwargs):
        raise AssertionError("Graph normalization must not generate coordinates")

    monkeypatch.setattr(rdDepictor, "Compute2DCoords", forbidden)
    monkeypatch.setattr(AllChem, "EmbedMolecule", forbidden)
    graph = normalize(PolymerSpec((("A", "*CCO*"),), 100))
    assert molecule(graph).GetNumConformers() == 0


def test_all_amides_protected_beyond_rdkit_default_match_limit():
    from island.conformations.graph_templates import partition

    mol = Chem.AddHs(Chem.MolFromSmiles("C" + "NC(=O)C" * 1005))
    fragments, _, _ = partition(mol)
    owner = {i: k for k, ids in enumerate(fragments) for i in ids}
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts("C(=O)N"), maxMatches=0)
    assert len(matches) == 1005
    assert all(owner[c] == owner[n] for c, _, n in matches)


def test_growth_exhaustion_is_bounded(monkeypatch):
    from island.exceptions import ConformationGenerationError

    monkeypatch.setattr(NeighborGrid, "clashes", lambda *args: True)
    with pytest.raises(ConformationGenerationError, match="exhausted"):
        grow_graph(
            Chem.AddHs(Chem.MolFromSmiles("CCCCCC")),
            settings=GraphTemplateSettings(attempts_per_fragment=2, max_rollbacks=1),
        )


@pytest.mark.parametrize(
    "smiles", ["c1ccc2ccccc2c1CC", "C1CCC2(CC1)CCCCC2CC", "C1CC2CCC1C2CC"]
)
def test_ring_membership_matches_symmetrized_ring_oracle(smiles):
    from island.conformations.graph_templates import partition

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    Chem.GetSymmSSSR(mol)
    cyclic = {b.GetIdx() for b in mol.GetBonds() if b.IsInRing()}
    parts, _, _ = partition(mol)
    owner = {i: k for k, ids in enumerate(parts) for i in ids}
    assert cyclic == {b.GetIdx() for b in mol.GetBonds() if b.IsInRing()}
    assert all(
        owner[mol.GetBondWithIdx(i).GetBeginAtomIdx()]
        == owner[mol.GetBondWithIdx(i).GetEndAtomIdx()]
        for i in cyclic
    )


@pytest.mark.parametrize("kind", ["comb", "star"])
def test_long_arms_do_not_strand_graft_anchors(kind):
    from scripts.validate_j157 import recipe as panel_recipe

    cfg = PolymerRecipe.from_dict(panel_recipe(kind, 100, 2026))
    mol = molecule(normalize(cfg.polymer_spec()))
    result, record = grow_graph(mol, seed=cfg.seed)
    assert identity(result) == identity(mol)
    assert record["validation"]["clashes"] == 0


def test_reuses_sanitized_ring_cache(monkeypatch):
    from island.conformations.graph_templates import partition

    mol = Chem.AddHs(Chem.MolFromSmiles("CCc1ccccc1OCC"))

    def forbidden(*args):
        raise AssertionError("Do not recompute the sanitized ring cache")

    monkeypatch.setattr(Chem, "GetSymmSSSR", forbidden)
    assert partition(mol)[0]


def test_incomplete_relative_anchor_has_clear_diagnostic():
    data = recipe()
    data.update(architecture="branched")
    data["polymer"]["branches"] = [{"anchor_repeat": 0, "psmiles": "*CC"}]
    with pytest.raises(ValueError, match="Both anchor_repeat and anchor_atom"):
        PolymerRecipe.from_dict(data)
