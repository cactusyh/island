import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from island.forcefields.opls_phosphate_ions import KINDS, MODELS, validate_source
from scripts.check_opls_polymer_profile import typed_atoms


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    path = tmp_path_factory.mktemp("phosphate") / "field"
    install("opls-phosphate-ions-v1", path)
    return path


@pytest.mark.parametrize(
    "smiles",
    [
        "COP(=O)([O-])OC",
        "COP(=O)([O-])[O-]",
        "COP(=O)([O-])OC.[Na+]",
        "COP(=O)([O-])[O-].[Na+].[Na+]",
    ],
)
def test_source_aa_charge_reconstruction_and_resonance(field, smiles):
    source = _field_sources("opls/2024/opls-aa", None, None)[2]
    charges = {}
    for line in (source / "opls/2024/src/oplsaa.par").read_text().splitlines():
        r = line.split()
        if (
            len(r) >= 6
            and r[0].isdigit()
            and r[1].isdigit()
            and 440 <= int(r[0]) <= 449
        ):
            charges[int(r[0])] = float(r[3])
    mapping = {
        kind + suffix: charges[first + i]
        for suffix, (first, _, _) in MODELS.items()
        for i, (kind, *_) in enumerate(KINDS)
    }
    mapping["na+"] = 1.0
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    a = assign_polymer_parameters(mol, "opls", field_dir=field)
    for typ, q in typed_atoms(a).values():
        assert q == pytest.approx(mapping[typ], abs=1e-8)
    assert sum(q for _, q in typed_atoms(a).values()) == pytest.approx(
        Chem.GetFormalCharge(mol), abs=1e-8
    )
    perm = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    b = assign_polymer_parameters(perm, "opls", field_dir=field)
    assert sorted(typed_atoms(a).values()) == sorted(typed_atoms(b).values())


@pytest.mark.parametrize(
    "smiles", ["COP(=O)(OC)OC", "COP(=O)(O)O", "CCOP(=O)([O-])OCC"]
)
def test_no_neutral_or_alkyl_transfer(field, smiles):
    with pytest.raises(ForceFieldError):
        assign_polymer_parameters(Chem.MolFromSmiles(smiles), "opls", field_dir=field)


def test_tampered_source_rejected(tmp_path):
    p = tmp_path / "opls/2024/src/oplsaa.par"
    p.parent.mkdir(parents=True)
    p.write_text("wrong source")
    with pytest.raises(ValueError, match="checksum"):
        validate_source(tmp_path)
