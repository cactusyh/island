"""Native equivalence includes ordering, fallback parameters and failure behavior."""

import contextlib
import io
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import patch

import pytest

pytest.importorskip("radonpy")
from radonpy.ff.gaff2 import GAFF2
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.radonpy import assign_radonpy
from island.forcefields.radonpy_topology import configure

SMILES = [
    "CCCCCC",
    "CCOCCO",
    "CC(C)(C)CC",
    "C1CCCCC1",
    "c1ccccc1",
    "c1ccncc1",
    "c1cc[nH]c1",
    "CC(=O)NCC",
    "CCOC(=O)N(C)C",
    "CCSCC",
    "CS(=O)(=O)C",
    "FC(F)(F)OC(F)(F)F",
    "CC(Cl)Br",
    "C[C@H](O)C(=O)O",
    "C/C=C/C",
    "C[NH3+]",
    "CC(=O)[O-]",
    "CCOP(=O)(OCC)OCC",
    "CC.CCO.c1ccccc1",
    "C[Si](C)(C)O[Si](C)(C)C",
]


def snapshot(mol):
    return {
        "graph": Chem.MolToSmiles(mol, isomericSmiles=True),
        "atoms": [
            a.GetPropsAsDict(includePrivate=True, includeComputed=False)
            for a in mol.GetAtoms()
        ],
        "bonds": [
            b.GetPropsAsDict(includePrivate=True, includeComputed=False)
            for b in mol.GetBonds()
        ],
        "terms": {
            kind: [term.to_dict() for term in getattr(mol, kind, [])]
            for kind in ("angles", "dihedrals", "impropers")
        },
    }


@pytest.mark.parametrize("smiles", SMILES)
@pytest.mark.parametrize("use_mdl", [False, True])
def test_native_order_parameters_and_failures_match(smiles, use_mdl):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    before = Chem.MolsToJSON([mol])
    outputs = []
    for mode in ("native", "indexed"):
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            try:
                result = assign_radonpy(
                    mol, "gaff2", charge="gasteiger", topology=mode, use_mdl=use_mdl
                )
                outputs.append((snapshot(result.mol), result.site_ids, log.getvalue()))
            except ForceFieldError as exc:
                outputs.append((type(exc), str(exc), log.getvalue()))
    assert outputs[0] == outputs[1]
    assert Chem.MolsToJSON([mol]) == before


@pytest.mark.parametrize("missing", [False, True])
def test_empirical_angles_and_missing_parameter_retries(missing):
    observations = []
    for mode in ("native", "indexed"):
        engine = GAFF2()
        configure(engine, mode)
        mol = Chem.AddHs(Chem.MolFromSmiles("CCC"))
        if missing:
            engine.param.at.clear()
        else:
            for key in ("hc,c3,c3", "c3,c3,hc"):
                del engine.param.at[key]
        with patch.object(
            engine, "empirical_angle_param", wraps=engine.empirical_angle_param
        ) as empirical:
            ok = engine.ff_assign(mol)
            observations.append((ok, snapshot(mol), empirical.call_count))
    assert observations[0] == observations[1]
    assert observations[0][2] > 0
    assert observations[0][0] is (not missing)


def test_changed_source_falls_back_and_no_global_patch(monkeypatch):
    from island.forcefields import radonpy_topology as module

    original = GAFF2.assign_atypes
    engine = GAFF2()
    assert configure(engine, "auto")["algorithm"] == "indexed-v1"
    assert GAFF2.assign_atypes is original
    assert GAFF2().assign_atypes.__func__ is original
    monkeypatch.setattr(module, "SOURCE_SHA256", {})
    assert configure(GAFF2(), "auto")["algorithm"] == "native"
    with pytest.raises(ValueError, match="pinned"):
        configure(GAFF2(), "indexed")
    with pytest.raises(ValueError, match="topology must"):
        configure(GAFF2(), "invalid")


@pytest.mark.parametrize("missing", [False, True])
def test_alternate_dihedral_types_and_missing_terms(missing):
    observations = []
    for mode in ("native", "indexed"):
        engine = GAFF2()
        configure(engine, mode)
        mol = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
        assert engine.ff_assign(mol)
        # Force the native alternate-type path at every carbon center.
        engine.alt_ptype["test-carbon"] = "c3"
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 6:
                atom.SetProp("ff_type", "test-carbon")
        if missing:
            engine.param.dt.clear()
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            ok = engine.assign_dtypes(mol)
        observations.append((ok, snapshot(mol), output.getvalue()))
    assert observations[0] == observations[1]
    assert observations[0][0] is (not missing)
    assert bool(observations[0][1]["terms"]["dihedrals"]) is (not missing)


def test_parallel_assignments_do_not_share_duplicate_state():
    mol = Chem.AddHs(Chem.MolFromSmiles("CCOCC"))
    reference = snapshot(assign_radonpy(mol, "gaff2", topology="native").mol)
    with ThreadPoolExecutor(max_workers=4) as pool:
        actual = list(
            pool.map(lambda _: snapshot(assign_radonpy(mol, "gaff2").mol), range(8))
        )
    assert all(row == reference for row in actual)
