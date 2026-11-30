"""Transfer must preserve the full graph and reject uncertain overlaps."""

import json
from dataclasses import replace

import pytest
from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_graph import _section
from island.forcefields.emc_profiles import install
from island.forcefields.opls_fragments import FragmentPlan, _records, fragment_plan
from island.workflows.recipe_config import RecipeForceField


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    path = tmp_path_factory.mktemp("j119") / "field"
    install("opls-polymer-v8", path)
    return path


def records(assignment, count):
    plan = FragmentPlan("", tuple(range(count)), (), (), tuple(range(count)))
    styles, atoms, owned = _records(assignment, plan)
    return styles, atoms, {i: tuple(sorted(v)) for i, v in owned.items()}


def test_boundary_protection_and_complete_cores():
    mol = Chem.AddHs(Chem.MolFromSmiles("C" * 35 + "Oc1ccccc1"))
    plans = fragment_plan(mol)
    assert len(plans) > 1
    assert set().union(*(set(p.core_sites) for p in plans)) == set(
        range(mol.GetNumAtoms())
    )
    for plan in plans:
        assert set(plan.core_sites) <= set(plan.safe_sites)
        assert None not in plan.safe_sites
        assert len(plan.mapping) == Chem.JSONToMols(plan.molecule_json)[0].GetNumAtoms()
        for a, b in plan.cut_bonds:
            bond = mol.GetBondBetweenAtoms(a, b)
            assert not bond.IsInRing()
            assert all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in (a, b))
    with pytest.raises(ValueError, match="guard"):
        fragment_plan(mol, radius=8, guard=6)


@pytest.mark.parametrize(
    "smiles",
    [
        "C" * 28,
        "C" * 14 + "c1ccc(Br)cc1",
        "C" * 14 + "c1ccc(F)cc1",
        "C" * 12 + "C(CCCCCCCCCCCC)CCCCCCCCCCCC",
        "C1" + "C" * 25 + "1",
    ],
)
def test_native_full_graph_parameter_parity(field, tmp_path, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    whole = assign_polymer_parameters(mol, "opls", field_dir=field)
    # Reverse atom order exercises canonical-cache mapping separately below.
    fragment = assign_polymer_parameters(
        mol,
        "opls",
        backend="opls-fragments",
        field_dir=field,
        directory=tmp_path / "fragments",
    )
    assert records(whole, mol.GetNumAtoms()) == records(fragment, mol.GetNumAtoms())
    assert _section(fragment.data, "Masses").strip()
    assert fragment.provenance["charge_correction"] is False
    assert fragment.provenance["physical_validation"] is False


def test_permutation_radius_and_cache(field, tmp_path):
    mol = Chem.AddHs(Chem.MolFromSmiles("C" * 28))
    actual = []
    for radius in (11, 13):
        result = assign_polymer_parameters(
            mol,
            "opls",
            backend="opls-fragments",
            field_dir=field,
            directory=tmp_path / str(radius),
            radius=radius,
        )
        actual.append(records(result, mol.GetNumAtoms()))
        assert result.provenance["native_backend_calls"] < len(
            result.provenance["fragments"]
        )
    assert actual[0] == actual[1]
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    whole = assign_polymer_parameters(reverse, "opls", field_dir=field)
    result = assign_polymer_parameters(
        reverse,
        "opls",
        backend="opls-fragments",
        field_dir=field,
        directory=tmp_path / "reverse",
    )
    assert records(whole, mol.GetNumAtoms()) == records(result, mol.GetNumAtoms())


def test_forged_manifest_rejected(field, tmp_path):
    import shutil
    from hashlib import sha256

    forged = tmp_path / "forged"
    shutil.copytree(field, forged)
    manifest = json.loads((forged / "profile.json").read_text())
    key = next(iter(manifest["installed"]))
    path = forged / key
    path.write_bytes(path.read_bytes() + b"\n# changed\n")
    manifest["installed"][key] = sha256(path.read_bytes()).hexdigest()
    (forged / "profile.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Unqualified"):
        assign_polymer_parameters(
            Chem.MolFromSmiles("CC"),
            "opls",
            backend="opls-fragments",
            field_dir=forged,
            directory=tmp_path / "result",
        )


def test_conflicting_and_incomplete_overlap_rejected(field, tmp_path, monkeypatch):
    import island.forcefields.opls_fragments as fragments

    original = fragments._records
    calls = 0

    def corrupt(assignment, plan):
        nonlocal calls
        styles, atoms, owned = original(assignment, plan)
        calls += 1
        if calls > 1:
            atoms = {i: (v[0], v[1] + 0.01) for i, v in atoms.items()}
        return styles, atoms, owned

    monkeypatch.setattr(fragments, "_records", corrupt)
    with pytest.raises(ValueError, match="Conflicting overlapping"):
        fragments.assign_fragmented_opls(
            Chem.MolFromSmiles("C" * 28), tmp_path / "conflict", field_dir=field
        )
    monkeypatch.setattr(fragments, "_records", original)
    planner = fragments.fragment_plan
    monkeypatch.setattr(
        fragments,
        "fragment_plan",
        lambda *a, **kw: [replace(p, safe_sites=()) for p in planner(*a, **kw)],
    )
    with pytest.raises(ValueError, match="Incomplete final-graph atom"):
        fragments.assign_fragmented_opls(
            Chem.MolFromSmiles("CC"), tmp_path / "incomplete", field_dir=field
        )


def test_recipe_requires_explicit_qualified_model():
    with pytest.raises(ValueError):
        RecipeForceField("opls", backend="fragments")
    with pytest.raises(ValueError):
        RecipeForceField("pcff", backend="fragments", profile="opls-polymer-v8")
    with pytest.raises(ValueError):
        RecipeForceField("opls", profile="opls-polymer-v8", fragment_radius=11)
    assert (
        RecipeForceField("opls", profile="opls-polymer-v8", backend="fragments").backend
        == "fragments"
    )
