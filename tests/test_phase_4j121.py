"""Chemical gap reports preserve complete inputs, uncertainty and denominators."""

import json
from pathlib import Path

import pytest
from rdkit import Chem

from island.forcefields.chemical_gaps import (
    gap_matrix,
    gap_record,
    input_graph,
    reported_terms,
)
from island.forcefields.polymer_context import polymer_context
from scripts.audit_opls_chemical_gaps import probe_jobs


def row(smiles="CN1C(=O)CCC1=O", **changes):
    return {
        "id": "probe",
        "panel": "test",
        "field": "opls",
        "mode": "graph",
        "smiles": smiles,
        "assigned": False,
        "failure": {"categories": ["atom_typing"], "diagnostic": "Missing rules."},
        **changes,
    }


@pytest.mark.parametrize(
    "smiles,substitution,sizes,fused,unsaturated",
    [
        ("CC(=O)NC(C)=O", "NH", [], False, False),
        ("CN1C(=O)CCC1=O", "N_alkyl", [5], False, False),
        ("O=C1N(c2ccccc2)C(=O)c2ccccc21", "N_aryl", [5], True, True),
        ("CN1C(=O)C=CC1=O", "N_alkyl", [5], False, True),
        ("O=C1CCCC(=O)N1", "NH", [6], False, False),
    ],
)
def test_imide_families_and_explicit_h_equivalence(
    smiles, substitution, sizes, fused, unsaturated
):
    mol = Chem.MolFromSmiles(smiles)
    for form in (
        mol,
        Chem.AddHs(mol),
        Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms())))),
    ):
        m = next(m for m in polymer_context(form)["motifs"] if m["motif"] == "imide")
        assert (
            m["imide_substitution"],
            m["imide_ring_sizes"],
            m["imide_fused"],
            m["imide_ring_unsaturated"],
        ) == (substitution, sizes, fused, unsaturated)


def test_backend_terms_are_not_site_localization_or_a_complete_inventory():
    message = (
        "Warning: increment pair {o2e, c4} not found.\n"
        "Warning: no torsion coefficients found for [a:b:c:d].\n"
        "Warning: no torsion coefficients found for [a:b:c:d].\n"
        "Warning: no improper coefficients found for [d:a:b:c].\n"
        "Warning: no rule found for {group, site} = {g0, 2}."
    )
    terms = reported_terms(message)
    assert len(terms) == 3
    assert all(t["localization"] == "not_reported" for t in terms)
    result = gap_record(row(failure={"categories": ["torsion"], "diagnostic": message}))
    assert not result["source_sites"]
    assert not result["motifs_overlapping_reported_sites"]
    assert not result["missing_inventory_complete"]
    assert "imide:N_alkyl" in result["labels"]


def test_chemical_identity_preserves_stereo_but_not_smiles_order():
    a = gap_record(row("C[C@H](F)Cl"))
    b = gap_record(row("Cl[C@@H](F)C"))
    opposite = gap_record(row("C[C@@H](F)Cl"))
    assert a["chemical_graph_sha256"] == b["chemical_graph_sha256"]
    assert a["input_sha256"] != b["input_sha256"]
    assert a["chemical_graph_sha256"] != opposite["chemical_graph_sha256"]


def test_end_groups_are_distinct_inputs_and_carbamic_acid_is_terminal():
    base = row()
    del base["smiles"]
    base.update(psmiles="*OC(=O)NCCCCC*", dp=3, end_groups=[None, None])
    a, b = gap_record(base), gap_record({**base, "end_groups": ["*C", "*C"]})
    assert a["chemical_graph_sha256"] != b["chemical_graph_sha256"]
    assert "carbamic_acid" in a["labels"] and "carbamic_acid" not in b["labels"]
    acid = next(m for m in a["motifs"] if m["motif"] == "carbamic_acid")
    assert "head_attachment" in acid["roles"]


def test_unbuildable_final_graph_retains_outcome_without_repeat_fallback():
    bad = row("*CC*")
    result = gap_matrix([bad])
    assert result["groups"]["test"]["attempted"] == 1
    assert result["groups"]["test"]["reconstruction_failures"] == 1
    assert result["records"][0]["labels"] == []


def test_reject_mixed_models_duplicate_records_and_unobserved_results():
    with pytest.raises(ValueError, match="Duplicate"):
        gap_matrix([row(), row()])
    with pytest.raises(ValueError, match="different parameter sources"):
        gap_matrix(
            [row(field_sha256={"prm": "a"}), row(id="other", field_sha256={"prm": "b"})]
        )
    with pytest.raises(ValueError, match="boolean"):
        gap_record(row(assigned="False"))
    with pytest.raises(ValueError, match="final-graph"):
        gap_record(row(mode="repeat"))
    with pytest.raises(ValueError, match="Successful"):
        gap_record(row(assigned=True))


def test_fixed_manifest_is_valid_and_construction_roles_are_retained():
    manifest = json.loads(
        Path("examples/validation/opls_chemical_environments_j121.json").read_text()
    )
    jobs = probe_jobs(manifest, Path("unused-field"), 15)
    assert len(jobs) == 43
    for name, role in [
        ("ether_alkane_block", "sequence_junction"),
        ("ether_branch", "branch_anchor"),
        ("finite_crosslink", "crosslink_anchor"),
    ]:
        job = next(j for j in jobs if j["id"] == name)
        result = gap_record({**job, "assigned": False})
        assert result["role_counts"][role] > 0
    with pytest.raises(ValueError, match="Duplicate chemical"):
        probe_jobs(
            {
                "schema": 1,
                "cases": [
                    {"id": "train", "smiles": "CCO", "role": "development"},
                    {"id": "holdout", "smiles": "OCC", "role": "holdout"},
                ],
            },
            Path("unused-field"),
            15,
        )
    with pytest.raises(ValueError, match="exactly one"):
        input_graph({"smiles": "CC", "psmiles": "*CC*"})
