from island.forcefields.emc_profiles import install
from island.workflows.recipe_config import RecipeForceField


def test_silyl_ether_keeps_parent_scalar_terms_and_has_own_charge_class(tmp_path):
    name = "pcff-silyl-ether-v1"
    assert RecipeForceField("pcff", profile=name).profile == name
    manifest = install(name, tmp_path / "field")
    frc = (tmp_path / "field" / "cff/pcff/pcff.frc").read_text()
    assert manifest["parent_profile"] == "pcff-polymer-v2"
    assert "osk sio -0.228621 0.228621" in frc
    assert "osk osk o o o o" in frc
