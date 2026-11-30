"""Bromobenzene source parity, domain boundaries and honest polymer localization."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_core import PolymerSpec, normalize
from island.forcefields.assignment_core.schema import Branch, Crosslink
from island.forcefields.assignment_diagnostics import assignment_failure
from island.forcefields.emc_profiles import install
from island.forcefields.polymer_context import polymer_context
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j116")
    for v in ("v6", "v7"):
        install("opls-polymer-" + v, root / v)
    return root


def assign(fields, mol, version="v7"):
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / version, backend_timeout=15
    )


@pytest.mark.parametrize(
    "smiles",
    [
        "Brc1ccccc1",
        "CCc1ccc(Br)cc1",
        "CCc1cccc(Br)c1",
        "CCc1c(Br)cccc1",
        "CCc1c(Br)cc(C)cc1",
        "Brc1ccc(CCCc2ccc(Br)cc2)cc1",
    ],
)
def test_source_model_and_permutation(fields, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    a = assign(fields, mol)
    atoms = typed_atoms(a)
    source = json.loads((fields / "v7/profile.json").read_text())["additional_source"]
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 35:
            continue
        for idx, ref in [
            (atom.GetIdx(), "730"),
            (atom.GetNeighbors()[0].GetIdx(), "729"),
        ]:
            q, sigma, eps = map(float, source["atom_rows"][ref].split()[3:6])
            kind, charge = atoms[idx]
            assert charge == pytest.approx(q, abs=1e-7)
            line = next(
                s
                for s in a.parameters.splitlines()
                if s.startswith("pair_coeff") and f"# {kind},{kind}" in s
            )
            assert list(map(float, line.split()[3:5])) == pytest.approx([eps, sigma])
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-6)
    order = list(reversed(range(mol.GetNumAtoms())))
    b = assign(fields, Chem.RenumberAtoms(mol, order))
    assert atoms == {order[i]: value for i, value in typed_atoms(b).items()}
    with pytest.raises(ForceFieldError):
        assign(fields, mol, "v6")


@pytest.mark.parametrize(
    "smiles",
    [
        "Brc1ccccc1Br",
        "Brc1ccc(F)cc1",
        "Brc1ccc(Cl)cc1",
        "Brc1ccc(O)cc1",
        "Brc1ccccn1",
        "Brc1cccc2ccccc12",
    ],
)
def test_scope_boundaries(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize(
    "smiles", ["CCCBr", "Fc1ccccc1", "Fc1ccccc1F", "COCCOC", "CCC#N", "CC(=O)NC"]
)
def test_inherited_models_unchanged(fields, smiles):
    mol = Chem.MolFromSmiles(smiles)
    a, b = [assign(fields, mol, v) for v in ("v6", "v7")]
    assert typed_atoms(a) == typed_atoms(b)
    assert a.parameters.replace(str(fields / "v6"), "FIELD") == b.parameters.replace(
        str(fields / "v7"), "FIELD"
    )


def test_end_group_chemistry_and_failure_attribution(fields):
    for ends, success in [((None, None), False), (("*C", None), True)]:
        graph = normalize(PolymerSpec((("A", "*OC(=O)NCCCCC*"),), 2, end_groups=ends))
        context = polymer_context(graph)
        acids = [m for m in context["motifs"] if m["motif"] == "carbamic_acid"]
        assert bool(acids) != success
        if success:
            assign(fields, graph)
        else:
            with pytest.raises(ForceFieldError) as caught:
                assign(fields, graph)
            failure = assignment_failure(caught.value, graph)
            assert "charge_increment" in failure["categories"]
            assert "head_attachment" in acids[0]["roles"]
            assert not failure["source_sites"]  # Do not fabricate localization.
            assert failure["polymer_context"]["motifs"] == context["motifs"]


def test_junctions_branches_and_crosslinks_are_construction_facts():
    graph = normalize(
        PolymerSpec(
            (("A", "*CC*"), ("B", "*CO*")),
            4,
            sequence=("A", "A", "B", "B"),
            branches=(Branch(3, "*CC"),),
            crosslinks=(Crosslink(1, 5),),
        )
    )
    context = polymer_context(graph)
    kinds = [r["kind"] for r in context["junctions"]]
    assert kinds.count("repeat_junction") == 2
    assert kinds.count("sequence_junction") == 1
    assert kinds.count("crosslink") == 1
    assert "branch_anchor" in context["sites"][2]["roles"]
    assert len(context["sites"]) == len(graph.atom_order)


def test_unknown_provenance_not_guessed_and_recipe_registration():
    context = polymer_context(Chem.MolFromSmiles("CC(=O)NC(C)=O"))
    assert context["provenance"] == "not_available"
    assert context["motifs"][0]["nitrogen_substitution"] == "NH"
    assert not any(row["roles"] for row in context["sites"])
    RecipeForceField("opls", profile="opls-polymer-v7")
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile="opls-polymer-v7")
