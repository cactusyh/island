from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors

from scripts.validate_j128_crystal import unit_cell


def test_crystallographic_cell_composition_and_density():
    pytest.importorskip("gemmi")
    mol, sides = unit_cell(Path("docs/evidence/phase_4j128/2221069.cif"))
    assert len(Chem.GetMolFrags(mol)) == 4
    assert mol.GetNumAtoms() == 104
    assert Descriptors.MolWt(mol) / (np.prod(sides) * 0.602214076) == pytest.approx(
        1.399, abs=0.001
    )
    xyz = mol.GetConformer().GetPositions()
    for bond in mol.GetBonds():
        length = np.linalg.norm(xyz[bond.GetBeginAtomIdx()] - xyz[bond.GetEndAtomIdx()])
        assert 0.88 < length < 1.65
