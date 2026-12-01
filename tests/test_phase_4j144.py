"""Junction models are explicit, source-bound opt-ins with no wildcard fallback."""

import pytest

from island.forcefields.emc_profiles import install
from island.forcefields.junction_transfers import opls_formamide, pcff_benzyl
from island.workflows.recipe_config import RecipeForceField


@pytest.mark.parametrize(
    "name,family,suffix",
    [
        ("pcff-benzyl-ester-research-v1", "pcff", "cff/pcff/pcff.frc"),
        ("opls-aryl-formamide-research-v1", "opls", "opls/2024/opls-aa.prm"),
    ],
)
def test_opt_in_source_provenance(tmp_path, name, family, suffix):
    pytest.importorskip("pyemc")
    RecipeForceField(family, profile=name)
    result = install(name, tmp_path / "field")
    assert "experimental_analogy" in result["model_status"]
    assert result["parent_installed"][suffix] != result["installed"][suffix]
    assert result["extension"]["physical_validation"].startswith("unqualified")


def test_pcff_transfer_keeps_nonzero_cross_term_and_central_bond():
    text = "#torsion_3 cff91\n 2.1 6 c c o_2 c_1 0 0 0 0 -0.1932 0\n#middle_bond-torsion_3 cff91\n 2.1 6 c c o_2 c_1 -5.4350 0 0\n#end\n"
    out = pcff_benzyl(text)
    assert "cp c o_2 c_1 -5.4350 0 0" in out
    assert "cp c o_2 c_1 0 0 0 0 -0.1932 0" in out
    with pytest.raises(ValueError, match="donor sections"):
        pcff_benzyl(text.replace("middle_bond-torsion_3", "unknown"))
    with pytest.raises(ValueError, match="changed"):
        opls_formamide("ITEM\tEND\t# TORSION\n")
