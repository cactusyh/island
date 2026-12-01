import json
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from island.epoxy.chemistry import SILANE, react, reference_reactions
from island.epoxy.parameters import compile_library
from island.forcefields.emc_profiles import install
from island.forcefields.pcff_vinyl_siloxane import FIELD_HASHES, PROFILE
from island.workflows.recipe_config import PolymerRecipe


def test_terminal_addition_conserves_mapped_atoms():
    _, _, [(before, event, after)] = reference_reactions(template=SILANE)
    assert CalcMolFormula(before) == CalcMolFormula(after)
    assert Chem.GetFormalCharge(after) == Chem.GetFormalCharge(before) == 0
    assert (
        after.GetBondBetweenAtoms(event.carbon, event.substituted_carbon).GetBondType()
        == Chem.BondType.SINGLE
    )
    assert after.GetBondBetweenAtoms(event.carbon, event.donor)
    assert (
        after.GetAtomWithIdx(event.hydrogen).GetNeighbors()[0].GetIdx()
        == event.substituted_carbon
    )
    assert len(SILANE.substrates(after)) == len(SILANE.substrates(before)) - 1
    assert len(SILANE.donors(after)) == len(SILANE.donors(before)) - 1
    with pytest.raises(ValueError):
        react(after, [event], SILANE)
    with pytest.raises(ValueError):
        react(before, [event, event], SILANE)


def test_out_of_scope_alkenes_and_hydrides():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC=C.C=C[Si](C)(C)C.C[SiH](C)C"))
    assert not SILANE.substrates(mol)
    assert not SILANE.donors(mol)


def test_recipe_functionality_and_field():
    raw = json.loads(
        Path("examples/validation/silicone_hydrosilylation_pcff.json").read_text()
    )
    recipe = PolymerRecipe.from_dict(raw)
    totals = recipe.material["functional_groups"]
    assert totals["vinyls"] == totals["donor_hydrogens"] == 12
    assert recipe.cure_config().template == SILANE
    raw["forcefield"]["profile"] = "pcff-silyl-ether-v1"
    with pytest.raises(ValueError, match="Hydrosilylation requires"):
        PolymerRecipe.from_dict(raw)


def test_library_rejects_unverified_vinyl_increment(tmp_path):
    field = tmp_path / "field"
    assert install(PROFILE, field)["installed"] == FIELD_HASHES
    with (field / "cff/pcff/pcff.frc").open("a") as f:
        f.write("\n")
    with pytest.raises(ValueError, match=PROFILE):
        compile_library(tmp_path / "lib", chemistry=SILANE.name, field_dir=field)
