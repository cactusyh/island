"""Validate genuine upstream LigParGen output without pretending to execute BOSS."""

import json
import os
from hashlib import sha256
from pathlib import Path

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_md import run_emc_md
from island.forcefields.ligpargen_backend import (
    assign_ligpargen,
    backend_status,
    import_ligpargen,
)

ROOT = Path(__file__).parent / "fixtures/ligpargen_j118"


def native(text=None, method="CM1A-LBCC"):
    text = (ROOT / "benzene.lammps.lmp").read_text() if text is None else text
    mol = Chem.MolFromMolFile(str(ROOT / "benzene.mol"), removeHs=False)
    return import_ligpargen(
        text, mol, source_sha256=sha256(text.encode()).hexdigest(), charge_method=method
    )


def test_upstream_source_pins_and_native_values():
    manifest = json.loads((ROOT / "source.json").read_text())
    for name, expected in manifest["files"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected
    a = native()
    assert len(a.site_groups) == 12
    assert "dihedral_style opls" in a.parameters
    assert "special_bonds lj/coul 0 0 0.5" in a.parameters
    assert "improper_style cvff" in a.parameters
    assert not a.provenance["physical_validation"]
    assert "Pair Coeffs" not in a.data


@pytest.mark.parametrize(
    "old,new",
    [
        ("12 atoms", "13 atoms"),
        ("24 dihedrals", "23 dihedrals"),
        ("0.070", "nan"),
        ("3.5500000", "-3.5500000"),
        ("12.011", "13.011"),
        ("0.030", "inf"),
    ],
)
def test_invalid_native_values_are_not_repaired(old, new):
    text = (ROOT / "benzene.lammps.lmp").read_text()
    assert old in text
    with pytest.raises((ValueError, ForceFieldError)):
        native(text.replace(old, new, 1))


def test_missing_interaction_and_unknown_charge_protocol():
    text = (ROOT / "benzene.lammps.lmp").read_text()
    # A header alone cannot make an incomplete torsion list appear complete.
    start = text.index("\nDihedrals\n")
    lines = text[start:].splitlines()
    first = next(line for line in lines if line.strip() and line.strip()[0].isdigit())
    text = text[:start] + text[start:].replace(first, "", 1)
    with pytest.raises(ForceFieldError):
        native(text)
    with pytest.raises(ValueError, match="CM1A"):
        native(method="gasteiger")


def test_missing_backend_fails_before_creating_output(tmp_path):
    status = backend_status(tmp_path / "boss", tmp_path / "provider")
    assert not status["ready"]
    with pytest.raises(ForceFieldError, match="dependencies unavailable"):
        assign_ligpargen(
            Chem.MolFromSmiles("CC"),
            tmp_path / "run",
            boss_dir=tmp_path / "boss",
            ligpargen_root=tmp_path / "provider",
            charge_method="CM1A",
        )
    assert not (tmp_path / "run").exists()
    with pytest.raises(ValueError, match="without EMC"):
        assign_polymer_parameters(
            Chem.MolFromSmiles("CC"), "opls", backend="ligpargen", field_dir=tmp_path
        )


def test_original_export_converts_and_runs_native_md(tmp_path):
    lammps = os.environ.get("ISLAND_ASSIGNMENT_LAMMPS")
    if not lammps:
        pytest.skip("Native LAMMPS unavailable")
    result = run_emc_md(
        native(), tmp_path / "md", steps=20, sample_every=10, lammps=lammps
    )
    assert result.steps == 20
    report = json.loads((tmp_path / "md/assignment.json").read_text())
    assert report["charge_method"] == "CM1A-LBCC"
    assert "emc_version" not in report
