"""Independent chemistry equivalence and mixed-repeat stereo policy acceptance."""

from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from island.builders import build_polymer_from_sequence
from island.chemistry import StereoRegularity, _sanitize, parse_psmiles
from island.chemistry.stereoregularity import assignments
from island.conformations.graph_templates import grow_graph
from island.forcefields.assignment_core.schema import PolymerSpec
from island.forcefields.assignment_core.topology import molecule, normalize
from island.workflows.recipe import _build_chain
from island.workflows.recipe_config import PolymerRecipe

LIBRARY = {"A": "*C[C@H](F)[C@@H](Cl)C*", "B": "*C[C@H](O)[C@@H](Br)C*"}
REFERENCES = (("A", 2, "R"), ("A", 4, "S"), ("B", 2, "S"), ("B", 4, "R"))
SEQUENCE = ("A", "B", "A", "A", "B", "B")


def chemical_snapshot(mol):
    """Atom-indexed chemistry, independent of incidental bond or ring ordering."""
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {
        "atoms": [
            (
                a.GetAtomicNum(),
                a.GetIsotope(),
                a.GetFormalCharge(),
                a.GetNumExplicitHs(),
                a.GetNumImplicitHs(),
                a.GetNumRadicalElectrons(),
                a.GetIsAromatic(),
                str(a.GetHybridization()),
                a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else None,
            )
            for a in mol.GetAtoms()
        ],
        "bonds": {
            tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): (
                str(b.GetBondType()),
                b.GetIsAromatic(),
                b.GetIsConjugated(),
                str(b.GetStereo()),
            )
            for b in mol.GetBonds()
        },
        "rings": {frozenset(r) for r in mol.GetRingInfo().AtomRings()},
    }


@pytest.mark.parametrize(
    "smiles",
    [
        "CCc1ccccc1OCC",
        "c1ccc2ccccc2c1CC",
        "C1CCC2(CC1)CCCCC2CC",
        "C1CC2CCC1C2CC",
        "C12C3C4C1C5C2C3C45",
        "c1ccccc1-c1ccccc1",
        "C/C=C/CC",
        r"C/C=C\CC",
        "C[C@H](F)CC[C@@H](O)C",
        "CC(=O)NCC",
        "C[n+]1ccccc1",
        "[O-][N+](=O)c1ccccc1",
        "c1cc[nH]c1",
        "C[Si](C)(C)O[Si](C)(C)C",
        "COP(=O)(O)OC",
        "CCS(=O)(=O)CC",
        "[13CH3][C@H](O)CC",
        "C[C@H](O)c1ccc(C/C=C/CC)cc1",
        "CC.O",
    ],
)
@pytest.mark.parametrize("explicit_h", [False, True])
def test_full_sanitization_matches_rdkit(smiles, explicit_h, monkeypatch):
    monkeypatch.setattr(_sanitize, "MIN_ATOMS", 0)
    source = Chem.MolFromSmiles(smiles, sanitize=False)
    reference = Chem.Mol(source)
    Chem.SanitizeMol(reference)
    if explicit_h:
        reference = Chem.AddHs(reference)
        source = Chem.Mol(reference)
        Chem.SanitizeMol(reference)
    observed = _sanitize.sanitize(Chem.Mol(source))
    assert chemical_snapshot(observed) == chemical_snapshot(reference)
    assert Chem.MolToSmiles(observed) == Chem.MolToSmiles(reference)
    # Independent bridge oracle: removing exactly one edge increases components.
    count = len(Chem.GetMolFrags(reference))
    expected = set()
    for b in reference.GetBonds():
        edit = Chem.RWMol(reference)
        edit.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        if len(Chem.GetMolFrags(edit)) > count:
            expected.add(b.GetIdx())
    assert _sanitize.bridge_indices(reference) == expected


@pytest.mark.parametrize("smiles", ["C(C)(C)(C)(C)C", "c1cccc1", "C[NH3]C", "cCC"])
def test_invalid_chemistry_is_not_repaired_by_optimization(smiles, monkeypatch):
    monkeypatch.setattr(_sanitize, "MIN_ATOMS", 0)
    source = Chem.MolFromSmiles(smiles, sanitize=False)
    with pytest.raises(ValueError):
        Chem.SanitizeMol(Chem.Mol(source))
    with pytest.raises(ValueError):
        _sanitize.sanitize(Chem.Mol(source))


def test_sanitization_retains_enhanced_stereo_groups(monkeypatch):
    monkeypatch.setattr(_sanitize, "MIN_ATOMS", 0)
    mol = Chem.MolFromSmiles("C[C@H](F)[C@H](O)C |&1:1,3|")
    before = Chem.MolToCXSmiles(mol)
    observed = _sanitize.sanitize(mol)
    assert Chem.MolToCXSmiles(observed) == before
    assert len(observed.GetStereoGroups()) == 1


def test_sanitization_older_rdkit_keeps_native_validation(monkeypatch):
    monkeypatch.setattr(_sanitize, "MIN_ATOMS", 0)
    monkeypatch.delattr(Chem, "CleanupAtropisomers", raising=False)
    valid = Chem.MolFromSmiles("c1cc[nH]c1", sanitize=False)
    assert Chem.MolToSmiles(_sanitize.sanitize(valid)) == "c1cc[nH]c1"
    with pytest.raises(ValueError):
        _sanitize.sanitize(Chem.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False))


@pytest.mark.parametrize("mode", ["isotactic", "syndiotactic"])
@pytest.mark.parametrize("axis", ["chain", "repeat_type"])
def test_mixed_multicenter_regular_patterns_and_3d(mode, axis):
    policy = StereoRegularity(mode, REFERENCES, axis=axis)
    system = build_polymer_from_sequence(
        LIBRARY,
        SEQUENCE,
        generate_3d=False,
        coordinate_method="graph_only",
        stereoregularity=policy,
    )
    states = system.metadata["polymer"]["explicit_stereo_assignments"]["states"]
    refs = {(label, atom): state for label, atom, state in REFERENCES}
    counts, expected = {label: 0 for label in LIBRARY}, []
    for r, label in enumerate(SEQUENCE):
        phase = r if axis == "chain" else counts[label]
        counts[label] += 1
        for atom in (2, 4):
            state = refs[label, atom]
            if mode == "syndiotactic" and phase % 2:
                state = {"R": "S", "S": "R"}[state]
            expected.append((r, atom, state))
    assert states == expected
    spec = PolymerSpec(
        tuple(LIBRARY.items()),
        len(SEQUENCE),
        sequence=SEQUENCE,
        stereoregularity=policy,
    )
    graph = molecule(normalize(spec))
    xyz_mol, _ = grow_graph(graph)
    Chem.RemoveStereochemistry(xyz_mol)
    Chem.AssignStereochemistryFrom3D(xyz_mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(xyz_mol, cleanIt=True, force=True)
    labels = [
        a.GetProp("_CIPCode") for a in xyz_mol.GetAtoms() if a.HasProp("_CIPCode")
    ]
    assert labels == [state for _, _, state in expected]


def test_atactic_coupling_counts_seed_and_library_order():
    library = {key: parse_psmiles(val) for key, val in LIBRARY.items()}
    sequence = ("A", "B") * 20
    policy = StereoRegularity("atactic", REFERENCES, axis="repeat_type", seed=17)
    result = assignments(library, sequence, policy)
    refs = {(label, index): state for label, index, state in REFERENCES}
    flips = {(r, i): state != refs[sequence[r], i] for r, i, state in result}
    assert all(flips[r, 2] == flips[r, 4] for r in range(40))
    assert sum(flips[r, 2] for r in range(0, 40, 2)) == 10
    assert sum(flips[r, 2] for r in range(1, 40, 2)) == 10
    assert result == assignments(
        dict(reversed(list(library.items()))), sequence, policy
    )
    assert result != assignments(library, sequence, replace(policy, seed=18))
    independent = assignments(
        library, sequence, replace(policy, coupling="independent")
    )
    assert independent != result
    assert result == assignments(library, sequence, policy)


def test_autodetection_and_achiral_spacers():
    lib = {
        **{k: parse_psmiles(v) for k, v in LIBRARY.items()},
        "C": parse_psmiles("*CC*"),
    }
    sequence = ("A", "C", "B", "A")
    got = assignments(lib, sequence, StereoRegularity("syndiotactic"))
    assert len(got) == 6 and all(r != 1 for r, _, _ in got)
    with pytest.raises(Exception, match="Unassigned backbone"):
        assignments(
            {"A": parse_psmiles("*NC(F)C*")}, ("A",), StereoRegularity("isotactic")
        )


def test_recipe_roundtrip_and_geometry_seed_independence(tmp_path):
    payload = {
        "architecture": "copolymer",
        "polymer": {
            "repeat_units": LIBRARY,
            "sequence": list(SEQUENCE),
            "stereoregularity": asdict(
                StereoRegularity("atactic", REFERENCES, seed=18)
            ),
        },
        "forcefield": {"name": "gaff2", "charge": "gasteiger"},
        "conformation": {"method": "graph_templates"},
    }
    cfg = PolymerRecipe.from_dict(payload)
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()
    a = _build_chain(cfg, tmp_path, conformer_seed=11)
    b = _build_chain(cfg, tmp_path, conformer_seed=12)
    assert chemical_snapshot(a) == chemical_snapshot(b)
    assert not np.array_equal(
        a.GetConformer().GetPositions(), b.GetConformer().GetPositions()
    )
    with pytest.raises(ValueError, match="choose_stereoregularity"):
        replace(cfg.polymer_spec(), tacticity="isotactic")
    with pytest.raises(ValueError, match="choose_stereoregularity"):
        replace(cfg.polymer_spec(), stereo_assignments=((0, 2, "R"),))


@pytest.mark.parametrize(
    "kwargs",
    [
        {"mode": "wrong"},
        {"axis": "unknown"},
        {"coupling": "unknown"},
        {"seed": True},
        {"inverted_fraction": float("nan")},
        {"references": (("A", 2, "R"), ("A", 2, "S"))},
    ],
)
def test_policy_rejects_invalid_settings(kwargs):
    with pytest.raises(ValueError):
        StereoRegularity(**{"mode": "atactic", **kwargs})


def test_example_rebuilds_identically_in_independent_processes():
    import json
    import os
    import subprocess
    import sys

    example = (
        Path(__file__).resolve().parents[1]
        / "examples/validation/j157_mixed_stereo.json"
    )
    script = """
import hashlib, json, sys
from pathlib import Path
from island.forcefields.assignment_core.topology import molecule, normalize
from island.workflows.recipe_config import PolymerRecipe
from island.workflows.recipe_conformation import generate
cfg = PolymerRecipe.from_dict(json.loads(Path(sys.argv[1]).read_text()))
graph = normalize(cfg.polymer_spec())
mol, record = generate(molecule(graph), cfg.conformation, cfg.seed)
print(json.dumps([hashlib.sha256(graph.molecule_json.encode()).hexdigest(),
                  hashlib.sha256(mol.GetConformer().GetPositions().tobytes()).hexdigest()]))
"""
    records = [
        json.loads(
            subprocess.check_output(
                [sys.executable, "-c", script, str(example)],
                text=True,
                env={**os.environ, "PYTHONHASHSEED": str(seed)},
            )
        )
        for seed in (11, 73)
    ]
    assert records[0] == records[1]


def test_schema2_preserves_mixed_stereo_policy():
    import json

    example = (
        Path(__file__).resolve().parents[1]
        / "examples/validation/j157_mixed_stereo.json"
    )
    payload = json.loads(example.read_text())
    material = {
        "schema": 2,
        "components": [
            {
                "name": "mixed",
                "count": 2,
                "architecture": payload["architecture"],
                "polymer": payload["polymer"],
            }
        ],
        "forcefield": payload["forcefield"],
        "conformation": payload["conformation"],
    }
    cfg = PolymerRecipe.from_dict(material)
    assert PolymerRecipe.from_dict(cfg.payload()).payload() == cfg.payload()


def test_finite_material_does_not_import_optional_network_search():
    import subprocess
    import sys

    script = """
import importlib.abc, sys
class NoScipy(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == 'scipy' or fullname.startswith('scipy.'):
            raise ImportError('Finite material must not require scipy')
sys.meta_path.insert(0, NoScipy())
from island.workflows.recipe_config import PolymerRecipe
cfg = PolymerRecipe.from_dict({
    'schema': 2,
    'components': [{'name': 'PE', 'count': 1, 'polymer': {
        'repeat_units': {'A': '*CC*'}, 'dp': 4, 'end_groups': [None, None]}}],
    'forcefield': {'name': 'gaff2', 'charge': 'gasteiger'},
    'conformation': {'method': 'graph_templates'}})
assert cfg.material['realized'][0]['atoms'] > 0
assert 'island.epoxy.network' not in sys.modules
"""
    subprocess.run([sys.executable, "-c", script], check=True, capture_output=True)


def test_evidence_rejects_source_drift_duplicates_and_corrupted_members(tmp_path):
    import json

    from scripts.archive_j157 import (
        bundle,
        check_denominator,
        digest,
        verify_archive,
        verify_panel,
        write,
    )

    with pytest.raises(ValueError, match="denominator"):
        check_denominator([{"case": "one", "status": "passed"}] * 2, ["one"])
    write(
        tmp_path / "provenance.json",
        {
            "source_files": {"source": "wrong"},
            "source_verified_after_run": True,
        },
    )
    with pytest.raises(ValueError, match="source"):
        verify_panel(tmp_path, [], {"source": "expected"})
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "result.json").write_text('{"value": 1}')
    record = bundle(raw, [raw / "result.json"], tmp_path / "raw.tar.gz")
    write(tmp_path / "archive-manifest.json", {"raw.tar.gz": record})
    # Bind the container, but deliberately change the expected inner hash:
    # container verification alone must not qualify corrupted member evidence.
    record["members"]["result.json"] = "0" * 64
    write(tmp_path / "archive-manifest.json", {"raw.tar.gz": record})
    write(
        tmp_path / "receipt.json",
        {
            "files": {
                name: digest(tmp_path / name)
                for name in ("raw.tar.gz", "archive-manifest.json")
            }
        },
    )
    with pytest.raises(ValueError, match="member content"):
        verify_archive(tmp_path)
    assert json.loads((raw / "result.json").read_text()) == {"value": 1}
