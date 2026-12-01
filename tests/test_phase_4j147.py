"""The source anion and neutral DMMP must never be conflated."""

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from island.forcefields.opls_methylphosphonate import PROFILE, validate_source
from scripts.audit_j147_sources import audit
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    path = tmp_path_factory.mktemp("j147") / "field"
    install(PROFILE, path)
    return path


@pytest.mark.parametrize("smiles", ["COP(=O)([O-])C", "COP(=O)([O-])C.[Na+]"])
def test_exported_atom_charges_equal_independent_boss_rows(field, smiles):
    source = _field_sources("opls/2024/opls-aa", None, None)[2]
    values = {}
    for line in (source / "opls/2024/src/oplsaa.par").read_text().splitlines():
        r = line.split()
        if (
            len(r) >= 6
            and r[0].isdigit()
            and r[1].isdigit()
            and 450 <= int(r[0]) <= 456
        ):
            values[int(r[0])] = float(r[3])
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    a = assign_polymer_parameters(mol, "opls", field_dir=field)
    types = {
        "p4mp": 450,
        "o1mp": 451,
        "o2mp": 452,
        "c4mpo": 453,
        "h1mpo": 454,
        "c4mpp": 455,
        "h1mpp": 456,
    }
    atoms = typed_atoms(a)
    for kind, charge in atoms.values():
        assert charge == pytest.approx(
            1 if kind == "na+" else values[types[kind]], abs=1e-8
        )
    assert sum(q for _, q in atoms.values()) == pytest.approx(
        Chem.GetFormalCharge(mol), abs=1e-8
    )


@pytest.mark.parametrize("smiles", ["COP(=O)(OC)C", "CCOP(=O)([O-])C", "CP(=O)(C)C"])
def test_out_of_scope_phosphorus_still_fails(field, smiles):
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)


def test_source_identity_and_tamper_guard(tmp_path):
    result = audit()
    assert result["native_DMMP"]["declared_charge"] == -1
    assert result["native_DMMP"]["atom_charge_sum"] == pytest.approx(-1)
    assert result["native_DMMP"]["graph_formal_charge"] == 0
    assert result["BOSS_450_456"]["reconstructed_charge"] == pytest.approx(-1)
    path = tmp_path / "opls/2024/src/oplsaa.par"
    path.parent.mkdir(parents=True)
    path.write_text("wrong source")
    with pytest.raises(ValueError, match="checksum"):
        validate_source(tmp_path)


def test_disconnected_probe_separates_ions_without_distorting_fragments():
    import numpy as np
    from rdkit.Chem import AllChem

    from scripts.benchmark_silicon import separate_fragments

    mol = Chem.AddHs(Chem.MolFromSmiles("CO.[Na+]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=173) == 0
    before = mol.GetConformer().GetPositions()
    fragments = Chem.GetMolFrags(mol)
    separate_fragments(mol)
    after = mol.GetConformer().GetPositions()
    for indices in fragments:
        old, new = before[list(indices)], after[list(indices)]
        assert np.allclose(old[:, None] - old[None, :], new[:, None] - new[None, :])
    assert after[list(fragments[1]), 0].min() - after[
        list(fragments[0]), 0
    ].max() == pytest.approx(6)
