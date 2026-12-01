import json
from pathlib import Path

import pytest

from island.epoxy import parameters
from island.epoxy.chemistry import monomer
from island.exceptions import ForceFieldError
from island.forcefields import opls_epoxy_thiol as model
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.emc_profiles import install
from island.workflows.recipe_config import PolymerRecipe


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    directory = tmp_path_factory.mktemp("thiol") / "field"
    manifest = install(model.PROFILE, directory)
    assert manifest["installed"] == model.FIELD_HASHES
    return directory


def test_thiol_recipe_selects_named_opls_field():
    recipe = json.loads(
        Path("examples/validation/dgeba_petmp_opls_j137.json").read_text()
    )
    assert PolymerRecipe.from_dict(recipe).cure_config().petmp == 2
    recipe["forcefield"]["profile"] = model.PARENT
    with pytest.raises(ValueError, match="PETMP requires"):
        PolymerRecipe.from_dict(recipe)


def test_compiler_refuses_changed_field_sources(tmp_path):
    field = tmp_path / "field"
    install(model.PROFILE, field)
    with (field / "opls/2024/opls-aa.prm").open("a") as f:
        f.write("\n")
    with pytest.raises(ValueError, match="OPLS PETMP requires"):
        parameters.compile_library(
            tmp_path / "lib",
            field="opls/2024/opls-aa",
            field_dir=field,
            chemistry="petmp",
        )
    assert not (tmp_path / "lib").exists()


@pytest.mark.parametrize(
    ("smiles", "typed"),
    [
        ("CSC[C@H](O)COC", True),
        ("CCSC[C@@H](O)COc1ccccc1", True),
        ("CCO", False),
        ("CCOCC", False),
    ],
)
def test_local_oxygen_type(field, smiles, typed):
    native = assign_emc_graph(monomer(smiles, 173), "opls", field_dir=field)
    assert (f"# {model.KIND}\n" in native.data) == typed


def test_ether_without_hydroxyl_keeps_original_missing_torsion(field):
    with pytest.raises(ForceFieldError, match=r"s2:c4s:c4oe:o2e"):
        assign_emc_graph(monomer("CSCCOC", 173), "opls", field_dir=field)


def test_joint_fit_excludes_confirmation_fragments():
    import numpy as np

    from scripts.fit_j137_thioether import fit_scans

    points, basis = [], []
    coefficients = np.array([1.2, -0.4, 2.8])
    for name in ["train-173", "train-719", "phenoxy-719", "ester-719", "adduct-541"]:
        for angle in range(-150, 181, 30 if name == "train-173" else 60):
            phi = np.deg2rad(angle)
            row = (1 + np.array([np.cos(phi), -np.cos(2 * phi), np.cos(3 * phi)])) / 2
            basis.append(row)
            points.append(
                {
                    "request": {
                        "name": name,
                        "calculation": "prepared_single_point",
                        "angle_deg": angle,
                    },
                    "qm_relative_kcal_mol": 173 * angle
                    if name == "adduct-541"
                    else row @ coefficients,
                    "mm_relative_kcal_mol": 0.0,
                }
            )
    assert np.allclose(fit_scans(points, np.array(basis), joint=True), coefficients)
