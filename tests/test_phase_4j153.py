"""A corrected typing decision must not fabricate missing phosphorus parameters."""

import json

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.forcefields.emc_typing_audit import parse_types, trace_typing
from island.forcefields.pcff.phosphorus_audit import (
    graph_queries,
    read_inventory,
    source_inventory,
)
from island.forcefields.pcff_phosphate_typing import PROFILE, templates
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j153")
    parent, new = root / "parent", root / "new"
    install("pcff-benzyl-ester-research-v1", parent)
    install(PROFILE, new)
    return parent, new


def test_optional_profile_keeps_numeric_table_and_parent(fields):
    parent, new = fields
    RecipeForceField("pcff", profile=PROFILE)
    assert (parent / "cff/pcff/pcff.frc").read_bytes() == (
        new / "cff/pcff/pcff.frc"
    ).read_bytes()
    manifest = json.loads((new / "profile.json").read_text())
    assert (
        manifest["extension"]["model_status"]
        == "native_typing_correction_no_new_parameters"
    )
    with pytest.raises(ValueError, match="Unexpected"):
        templates("wrong template")
    with pytest.raises(ValueError, match="Unexpected"):
        templates((new / "cff/pcff/pcff_templates.dat").read_text())


@pytest.mark.parametrize("smiles", ["COP(=O)(OC)OC", "COP(=O)(OC)C", "CP(=O)(O)O"])
def test_neutral_phosphorus_oxygen_is_not_anionic(fields, tmp_path, smiles):
    parent, new = fields
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    before = trace_typing(mol, "pcff", tmp_path / "parent", field_dir=parent)
    after = trace_typing(mol, "pcff", tmp_path / "new", field_dir=new)
    reverse = trace_typing(
        mol, "pcff", tmp_path / "reverse", field_dir=new, traversal="reverse"
    )
    assert before["typed_complete"] and after["typed_complete"]
    assert after["atoms"] == reverse["atoms"]
    assert any(a["type"] == "o-" for a in before["atoms"])
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "O":
            continue
        phosphorus_bond = next(
            b for b in atom.GetBonds() if b.GetOtherAtom(atom).GetSymbol() == "P"
        )
        assert after["atoms"][atom.GetIdx()]["type"] == (
            "o="
            if phosphorus_bond.GetBondTypeAsDouble() == 2
            else "oh"
            if any(n.GetSymbol() == "H" for n in atom.GetNeighbors())
            else "o"
        )
    assert after["native_application_exit_code"] != 0
    with pytest.raises(ForceFieldError, match="Missing force field parameters"):
        assign_polymer_parameters(mol, "pcff", field_dir=new)


@pytest.mark.parametrize("smiles", ["COP(=O)([O-])OC", "COP(=O)([O-])[O-]"])
def test_charged_terminal_oxygen_retains_source_identity(fields, tmp_path, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    trace = trace_typing(mol, "pcff", tmp_path / "ions", field_dir=fields[1])
    assert trace["typed_complete"]
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "O":
            assert trace["atoms"][atom.GetIdx()]["type"] == (
                "o-" if atom.GetDegree() == 1 else "o"
            )
    assert trace["native_application_exit_code"] != 0


@pytest.mark.parametrize("smiles", ["CP(C)C", "CCO", "CC(=O)OC", "CC(=O)[O-]"])
def test_unrelated_source_assignments_unchanged(fields, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    a, b = [assign_polymer_parameters(mol, "pcff", field_dir=p) for p in fields]
    assert typed_atoms(a) == typed_atoms(b)
    assert a.parameters.replace(str(fields[0]), "<field>") == b.parameters.replace(
        str(fields[1]), "<field>"
    )


def test_full_source_queries_keep_couplings_and_provenance(fields, tmp_path):
    frc = fields[1] / "cff/pcff/pcff.frc"
    inventory = source_inventory(frc)
    assert len(inventory["atom_types"]) == 2
    assert len(inventory["increments"]) == 41
    assert any("polyphosphazene" in r["text"] for r in inventory["references"])
    trace = trace_typing(
        Chem.MolFromSmiles("CP(=O)(C)C"),
        "pcff",
        tmp_path / "oxide",
        field_dir=fields[1],
    )
    queries = graph_queries(trace, frc)
    assert queries["simulation_readiness"] == "not_assessed"
    assert queries["native_emc_resolution_parity"] == "unverified"
    assert any(
        q["resolution"]["status"] == "missing" for q in queries["charge_queries"]
    )
    assert {
        "quartic_bond",
        "quartic_angle",
        "torsion_3",
        "angle-angle",
        "bond-angle",
        "middle_bond-torsion_3",
    } <= {q["family"] for q in queries["interactions"]}
    trace["field_sha256"]["cff/pcff/pcff.frc"] = "wrong"
    with pytest.raises(ValueError, match="hashes"):
        graph_queries(trace, frc)
    altered = tmp_path / "bad.frc"
    altered.write_text(frc.read_text() + "\n#quartic_bond cff91\n")
    with pytest.raises(ValueError, match="after source"):
        read_inventory(altered)


def test_trace_rejects_unbound_duplicate_and_foreign_sites():
    context = "core/field/apply/rules.c:366 [g0] site = 0, connect = 0\n"
    value = "core/field/apply/rules.c:457 type[0] = p=\n"
    assert parse_types(context + value, {"g0": [4]}) == {4: "p="}
    with pytest.raises(ValueError, match="Unbound"):
        parse_types(value, {"g0": [4]})
    with pytest.raises(ValueError, match="Repeated"):
        parse_types((context + value) * 2, {"g0": [4]})
    with pytest.raises(ValueError, match="outside"):
        parse_types(context + value, {"g1": [4]})
