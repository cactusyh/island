"""Public model parity and checkpoint controls for J155."""

import json
import os
from dataclasses import asdict

import pytest
from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.capabilities import probe
from island.forcefields.models import (
    PFPE_MODEL,
    PROFILE_FIELDS,
    catalog,
    dependencies,
    describe_model,
)
from island.workflows.recipe import run_recipe
from island.workflows.recipe_config import PolymerRecipe, RecipeForceField, RecipeMD
from island.workflows.recipe_preflight import preflight_recipe


def recipe(family="opls", model=None):
    ff = {"name": family}
    if model:
        ff["model"] = model
    if family in ("gaff", "gaff2"):
        ff["charge"] = "gasteiger"
    return {
        "architecture": "homopolymer",
        "polymer": {"repeat_units": {"A": "*CC*"}, "dp": 2, "end_groups": ["*C", "*C"]},
        "chains": 2,
        "density_g_cm3": 0.3,
        "forcefield": ff,
        "md": {
            "nvt_steps": 20,
            "npt_steps": 20,
            "production_steps": 20,
            "sample_every": 10,
            "segment_steps": 20,
        },
    }


def engines():
    pytest.importorskip("radonpy")
    if not all(
        os.environ.get(k) for k in ("ISLAND_ASSIGNMENT_LAMMPS", "ISLAND_PACKMOL")
    ):
        pytest.skip("Native integration requires LAMMPS/PACKMOL")
    return {
        "lammps": os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        "packmol": os.environ["ISLAND_PACKMOL"],
    }


def test_catalog_has_unique_explicit_identities():
    models = catalog()
    ids = [m["id"] for m in models]
    assert len(ids) == len(set(ids))
    assert set(PROFILE_FIELDS) <= set(ids)
    assert {"radonpy:gaff", "radonpy:gaff2", PFPE_MODEL} <= set(ids)
    assert all(
        m["physical_validation"] == "system_and_state_dependent_unmeasured"
        for m in models
    )


@pytest.mark.parametrize(
    "family,model,options",
    [
        ("opls", PFPE_MODEL, {"backend": "pfpe"}),
        ("opls", "opls-source-domains-v1", {"profile": "opls-source-domains-v1"}),
        ("pcff", "pcff-polymer-v2", {"profile": "pcff-polymer-v2"}),
        ("gaff2", "radonpy:gaff2", {"charge": "gasteiger"}),
    ],
)
def test_new_selector_canonicalizes_to_legacy_recipe(family, model, options):
    opts = {"charge": "gasteiger"} if family == "gaff2" else {}
    selected = RecipeForceField(family, model=model, **opts)
    old = RecipeForceField(family, **options)
    assert asdict(selected) == asdict(old)
    assert "model" not in asdict(selected)
    payload = PolymerRecipe.from_dict(recipe(family, model)).payload()
    assert "kspace_accuracy" not in payload["md"]
    assert PolymerRecipe.from_dict(payload).payload() == payload


@pytest.mark.parametrize(
    "family,options",
    [
        ("pcff", {"model": PFPE_MODEL}),
        ("opls", {"model": PFPE_MODEL, "profile": "opls-source-domains-v1"}),
        ("opls", {"model": "emc:opls/2024/opls-aa", "field_dir": "/some/field"}),
        ("gaff", {"model": "unknown", "charge": "gasteiger"}),
        ("opls", {"model": "pcff-polymer-v2"}),
    ],
)
def test_conflicting_model_selectors_are_rejected(family, options):
    with pytest.raises(ValueError):
        RecipeForceField(family, **options)
    with pytest.raises(ValueError):
        assign_polymer_parameters(Chem.MolFromSmiles("CC"), family, **options)


@pytest.mark.parametrize("value", [0, 1, -1, True, float("nan"), float("inf")])
def test_kspace_override_is_validated(value):
    with pytest.raises(ValueError):
        RecipeMD(kspace_accuracy=value)


def test_doctor_distinguishes_assignment_dependencies_and_simulation():
    result = dependencies(
        "opls", model=PFPE_MODEL, lammps="/missing/lmp", packmol="/missing/packmol"
    )
    assert result["assignment_dependencies_found"]
    assert not result["simulation_dependencies_found"]
    assert not any(r["name"] == "emc" for r in result["dependencies"])
    assert result["validation"].startswith("discovery_only")


def test_pfpe_capability_probe_uses_selected_model():
    result = probe(Chem.MolFromSmiles("FC(F)(F)OC(F)(F)F"), "opls", model=PFPE_MODEL)
    assert result["assignment"] == "passed", result
    assert result["model"]["id"] == PFPE_MODEL
    assert result["dynamics"] == result["properties"] == "unmeasured"


@pytest.mark.parametrize(
    "family,model",
    [
        ("gaff", None),
        ("gaff2", None),
        ("pcff", "pcff-polymer-v2"),
        ("opls", "opls-source-domains-v1"),
    ],
)
def test_native_model_agrees_between_public_entrypoints(tmp_path, family, model):
    kwargs = engines()
    payload = recipe(family, model)
    pre = preflight_recipe(payload, tmp_path / "preflight")
    assert pre["all_checked_graphs_assigned"], pre
    assert pre["records"][0]["model"] == pre["model"]
    from island.workflows.recipe_preflight import finite_graphs

    built = finite_graphs(PolymerRecipe.from_dict(payload))
    _, build = next(built)
    options = (
        {"charge": "gasteiger"} if family in ("gaff", "gaff2") else {"model": model}
    )
    direct = assign_polymer_parameters(build(), family, **options)
    assert direct.model == pre["model"]
    out = tmp_path / "run"
    result = run_recipe(payload, out, **kwargs)
    assert result["status"] == "completed"
    assert result["model"] == pre["model"] == result["assignment"]["model"]
    assert not result["legacy_execution_binding"]
    assert all(
        s["execution_identity_sha256"] == result["execution"]["identity_sha256"]
        for s in result["stages"]
    )
    assert run_recipe(payload, out, **kwargs) == result


def test_new_execution_cannot_lose_its_binding(tmp_path):
    kwargs = engines()
    payload = recipe("gaff2")
    out = tmp_path / "run"
    run_recipe(payload, out, stop_after="nvt", **kwargs)
    path = out / "field/execution.json"
    path.unlink()
    cp = out / "field/checkpoint.json"
    manifest = json.loads(cp.read_text())
    manifest.pop("execution.json")
    cp.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Missing model/numerical binding"):
        run_recipe(payload, out, **kwargs)


def test_changed_effective_defaults_rejected_on_resume(tmp_path, monkeypatch):
    from island.workflows import recipe_model

    kwargs = engines()
    payload = recipe("gaff2")
    out = tmp_path / "run"
    run_recipe(payload, out, stop_after="nvt", **kwargs)
    describe = recipe_model.description
    monkeypatch.setattr(
        recipe_model,
        "description",
        lambda ff: {**describe(ff), "default_pppm_accuracy": 1e-7},
    )
    with pytest.raises(ValueError, match="numerical settings changed"):
        run_recipe(payload, out, **kwargs)


def test_installed_source_metadata_cannot_hide_modified_library(tmp_path):
    from island.forcefields.emc_profiles import install

    field = tmp_path / "field"
    install("pcff-polymer-v2", field)
    a = assign_polymer_parameters(Chem.MolFromSmiles("CC"), "pcff", field_dir=field)
    assert a.model["id"] == "pcff-polymer-v2"
    p = field / "cff/pcff/pcff.frc"
    p.write_text(p.read_text() + "\n! changed\n")
    with pytest.raises(ValueError, match="source changed"):
        assign_polymer_parameters(Chem.MolFromSmiles("CC"), "pcff", field_dir=field)


def test_specific_model_scopes_and_physical_limits_are_visible():
    carbamate = describe_model("opls", model="opls-tertiary-carbamate-research-v1")
    assert "N,N-dialkyl" in carbamate["domain"]
    assert carbamate["evidence"] == "source_class_charge_reconstruction"
    phosphate = describe_model("pcff", model="pcff-phosphate-typing-v1")
    assert "remain missing" in phosphate["domain"]
    bromide = describe_model("opls", model="opls-para-bromo-aryl-ether-v1")
    assert "incorrect signs" in bromide["domain"]
    with pytest.raises(ValueError):
        describe_model("gaff", profile="typo")
    with pytest.raises(ValueError):
        describe_model("opls", charge="gasteiger")
