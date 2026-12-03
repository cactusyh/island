"""Explicit model identities shared by assignment, recipes and dependency checks.

Selecting a family keeps its historical backend. Named models select complete
source libraries; descriptors do not assert that an arbitrary graph is covered.
"""

import argparse
import json
import os
import shutil
from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path

from island.forcefields.emc import FIELDS
from island.forcefields.radonpy import FAMILIES, QM_CHARGES

PFPE_MODEL = "black2017-pfpe-model3-v1"
PROFILE_FIELDS = {
    "pcff-phosphate-typing-v1": "pcff",
    "opls-phosphate-ions-v1": "opls/2024/opls-aa",
    "opls-silyl-ether-research-v1": "opls/2024/opls-aa",
    "opls-source-domains-v1": "opls/2024/opls-aa",
    "opls-tertiary-carbamate-research-v1": "opls/2024/opls-aa",
    "opls-methylphosphonate-v1": "opls/2024/opls-aa",
    "pcff-benzyl-ester-research-v1": "pcff",
    "opls-aryl-formamide-research-v1": "opls/2024/opls-aa",
    "pcff-carboxamide-v1": "pcff",
    "pcff-polymer-v2": "pcff",
    "pcff-silyl-ether-v1": "pcff",
    "pcff-vinyl-siloxane-v1": "pcff",
    "opls-epoxy-amine-v1": "opls/2024/opls-aa",
    "opls-polymer-v1": "opls/2024/opls-aa",
    "opls-polymer-v2": "opls/2024/opls-aa",
    "opls-polymer-v3": "opls/2024/opls-aa",
    "opls-polymer-v4": "opls/2024/opls-aa",
    "opls-polymer-v5": "opls/2024/opls-aa",
    "opls-polymer-v6": "opls/2024/opls-aa",
    "opls-polymer-v7": "opls/2024/opls-aa",
    "opls-polymer-v8": "opls/2024/opls-aa",
    "opls-polymer-v9": "opls/2024/opls-aa",
    "opls-polymer-v10": "opls/2024/opls-aa",
    "opls-junction-research-v1": "opls/2024/opls-aa",
    "opls-junction-research-v2": "opls/2024/opls-aa",
    "opls-imide-research-v1": "opls/2024/opls-aa",
    "opls-epoxy-thiol-v1": "opls/2024/opls-aa",
    "opls-siloxane-research-v1": "opls/2024/opls-aa",
    "opls-para-bromo-aryl-ether-v1": "opls/2024/opls-aa",
    "opls-polymer-research-j131": "opls/2024/opls-aa",
    "opls-imide-fit-v1": "opls/2024/opls-aa",
    "opls-cyclic-aryl-ether-v1": "opls/2024/opls-aa",
    "opls-fluoro-bridge-v1": "opls/2024/opls-aa",
    "opls-nitrile-fit-v1": "opls/2024/opls-aa",
}


MODEL_DETAILS = {
    "pcff-carboxamide-v1": (
        "Neutral carboxamide nitrogen source typing.",
        "source_typing_extension",
        "docs/phase_4j99.md",
    ),
    "pcff-polymer-v2": (
        "Source-defined amide, formamide, urethane and polymer junction typing.",
        "source_typing_extension",
        "docs/phase_4j111.md",
    ),
    "pcff-silyl-ether-v1": (
        "Selected siloxane ends and silyl ether environments.",
        "scoped_research_extension",
        "docs/phase_4j139.md",
    ),
    "pcff-vinyl-siloxane-v1": (
        "Selected vinyl/Si-H siloxane precursors and hydrosilylation products.",
        "scoped_research_extension",
        "docs/phase_4j141.md",
    ),
    "pcff-benzyl-ester-research-v1": (
        "Selected benzyl ester junctions and inherited siloxane scopes.",
        "experimental_analogy",
        "docs/phase_4j144.md",
    ),
    "pcff-phosphate-typing-v1": (
        "Separates neutral P=O oxygen from anionic oxygen; complete P=O parameters remain missing.",
        "source_typing_correction",
        "docs/phase_4j153.md",
    ),
    "opls-source-domains-v1": (
        "Selected saturated cyclic amines, disulfides and exocyclic carbonyl junctions.",
        "source_typing_with_inherited_research_models",
        "docs/phase_4j149.md",
    ),
    "opls-tertiary-carbamate-research-v1": (
        "Neutral acyclic O-alkyl N,N-dialkyl carbamates with saturated N-alpha substituents.",
        "source_class_charge_reconstruction",
        "docs/phase_4j154c.md",
    ),
    "opls-phosphate-ions-v1": (
        "Specified dimethyl phosphate(-1), methyl phosphate(-2) and their tested salts.",
        "source_identified_ionic_models",
        "docs/phase_4j151.md",
    ),
    "opls-methylphosphonate-v1": (
        "Methylphosphonic acid monomethyl ester anion and tested salts.",
        "source_identified_ionic_model",
        "docs/phase_4j147.md",
    ),
    "opls-silyl-ether-research-v1": (
        "Methyl/primary/secondary saturated C-O-Si(CH3)3; backbone reaction junctions remain outside scope.",
        "experimental_esp_torsion_fit",
        "docs/phase_4j150.md",
    ),
    "opls-siloxane-research-v1": (
        "Selected finite neutral siloxanes; bulk qualification remains incomplete.",
        "experimental_research_model",
        "docs/phase_4j140.md",
    ),
    "opls-epoxy-thiol-v1": (
        "DGEBA/PETMP beta-hydroxy thioether reaction environment; independent torsion errors remain.",
        "experimental_torsion_fit",
        "docs/phase_4j137.md",
    ),
    "opls-epoxy-amine-v1": (
        "Selected DGEBA/PACM epoxy-amine precursor/product source environments.",
        "source_typing_extension",
        "docs/phase_4j100.md",
    ),
    "opls-para-bromo-aryl-ether-v1": (
        "Selected para-alkoxy bromophenyl environments; tested Br-O contact energies have incorrect signs.",
        "source_transfer_with_known_physical_errors",
        "docs/phase_4j133.md",
    ),
    "opls-polymer-research-j131": (
        "Scoped imide, fluorinated bridge and fused ether models.",
        "experimental_research_models",
        "docs/phase_4j131.md",
    ),
}


def normalize_selector(name, *, model=None, profile=None, backend=None):
    """Resolve a named model to the existing explicit backend/profile options."""
    if name not in (*FIELDS, *FAMILIES):
        raise ValueError(f"Unknown force field {name!r}")
    if model is not None:
        if model == PFPE_MODEL:
            if name != "opls" or profile is not None or backend not in (None, "pfpe"):
                raise ValueError(
                    "PFPE model requires opls without a conflicting profile/backend"
                )
            backend = "pfpe"
        elif model in PROFILE_FIELDS:
            if profile not in (None, model) or backend not in (
                None,
                "opls-fragments",
                "fragments",
            ):
                raise ValueError("Model conflicts with profile/backend")
            profile = model
        elif (
            model != (f"radonpy:{name}" if name in FAMILIES else f"emc:{FIELDS[name]}")
            or profile
            or backend
        ):
            raise ValueError(f"Unknown or conflicting model {model!r} for {name}")
    if profile and (
        profile not in PROFILE_FIELDS or PROFILE_FIELDS[profile] != FIELDS.get(name)
    ):
        raise ValueError("Profile must match the field")
    if backend not in (None, "pfpe", "fragments", "opls-fragments", "ligpargen"):
        raise ValueError("Unknown explicit assignment backend")
    if backend in ("pfpe", "ligpargen") and (name != "opls" or profile is not None):
        raise ValueError("Standalone OPLS backend conflicts with field/profile")
    return profile, backend


def installed_profile(directory):
    """Check an installed manifest and every declared file before using its identity."""
    if directory is None:
        return None
    root = Path(directory).resolve()
    path = root / "profile.json"
    if not path.exists():
        return None
    manifest = json.loads(path.read_text())
    files = manifest.get("installed")
    if not isinstance(files, dict) or not files:
        raise ValueError("Installed profile requires source hashes")
    for relative, expected in files.items():
        source = (root / relative).resolve()
        if (
            not source.is_relative_to(root)
            or sha256(source.read_bytes()).hexdigest() != expected
        ):
            raise ValueError(f"Installed profile source changed: {relative}")
    return manifest


def describe_model(
    name,
    *,
    model=None,
    profile=None,
    backend=None,
    charge=None,
    field_dir=None,
    fragment_radius=None,
):
    """Describe the explicit source model; actual assignment verifies its graph domain."""
    profile, backend = normalize_selector(
        name, model=model, profile=profile, backend=backend
    )
    if (profile or model is not None) and field_dir is not None:
        raise ValueError("Select a profile/model or an installed field_dir")
    manifest = (
        installed_profile(field_dir) if backend not in ("pfpe", "ligpargen") else None
    )
    if manifest:
        profile = manifest.get("profile")
        if profile in PROFILE_FIELDS and PROFILE_FIELDS[profile] != FIELDS.get(name):
            raise ValueError("Installed profile does not match the requested field")
    field = name if name in FAMILIES else FIELDS[name]
    engine = "radonpy" if name in FAMILIES else "emc"
    identity = profile or f"{engine}:{field}"
    evidence = "native_source"
    domain = "Selected native library; the complete graph must pass assignment."
    references = ["docs/reference_assignment_zh.md"]
    if profile:
        evidence = "profile_dependent_research_scope"
        domain = "Pinned profile and inherited model scopes; complete-graph assignment is required."
        references = ["docs/phase_4j148_j152.md"]
    if profile in MODEL_DETAILS:
        scope, evidence, reference = MODEL_DETAILS[profile]
        domain = (
            scope + " Inherited scopes apply; complete-graph assignment is required."
        )
        references = [reference]
    if manifest and profile not in PROFILE_FIELDS:
        identity = f"external:{engine}:{field}:{profile or 'unnamed'}"
        evidence = "external_library_requires_qualification"
        domain = "Caller-supplied installed library; its chemical scope requires qualification."
    if backend == "pfpe":
        if field_dir is not None or charge is not None:
            raise ValueError(
                "PFPE uses its complete source model without field/charge overrides"
            )
        identity, engine, evidence = (
            PFPE_MODEL,
            "island-pfpe",
            "published_model_numerically_verified",
        )
        domain = "Neutral acyclic saturated PFPE, Krytox-like branches and matched Zdol CH2OH ends."
        references = [
            "docs/phase_4j154b_pfpe_transfer.md",
            "doi:10.1021/acs.jpcb.7b00891",
        ]
    elif backend == "ligpargen":
        identity, engine = "ligpargen:opls", "ligpargen"
        domain = "Explicit local LigParGen/BOSS assignment; source and charge method must be verified."
    elif backend in ("fragments", "opls-fragments"):
        if name != "opls" or profile not in (
            "opls-polymer-v6",
            "opls-polymer-v7",
            "opls-polymer-v8",
        ):
            raise ValueError("Fragment models require an explicit OPLS v6-v8 profile")
        identity = f"opls-fragments:{profile}"
        references = ["docs/phase_4j119.md"]
    elif field_dir is not None and manifest is None:
        identity = f"custom:{engine}:{field}"
        evidence = "external_library_requires_qualification"
    if name in FAMILIES and charge not in (None, "zero", "gasteiger", *QM_CHARGES):
        raise ValueError("Unknown RadonPy charge method")
    if name not in FAMILIES and backend != "ligpargen" and charge is not None:
        raise ValueError("PCFF/OPLS use charges from their selected source model")
    if backend == "ligpargen" and charge not in ("CM1A", "CM1A-LBCC"):
        raise ValueError("LigParGen requires explicit CM1A or CM1A-LBCC charges")
    result = {
        "schema": 1,
        "id": identity,
        "family": name
        if name in FAMILIES
        else "pcff"
        if field.startswith("pcff")
        else "opls",
        "native_field": field,
        "engine": engine,
        "profile": profile,
        "backend": "opls-fragments" if backend == "fragments" else backend,
        "charge_method": charge
        if name in FAMILIES or backend == "ligpargen"
        else "Black2017 SI S5/S6"
        if backend == "pfpe"
        else "native source charges",
        "domain": domain,
        "evidence": evidence,
        "references": references,
        "physical_validation": "system_and_state_dependent_unmeasured",
        "default_pppm_accuracy": 1e-6 if backend == "pfpe" else 1e-5,
    }
    if backend in ("fragments", "opls-fragments"):
        result["fragment_radius"] = fragment_radius or 11
    return result


def bind_model(description, source_hashes):
    """Portable identity bound to the numerical sources, independent of install paths."""
    result = {**description, "source_sha256": dict(source_hashes)}
    result["identity_sha256"] = sha256(
        json.dumps(result, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    return result


def assignment_model(description, assignment):
    hashes = getattr(assignment, "field_sha256", None)
    if hashes is None:
        hashes = {assignment.family + ".json": assignment.database_sha256}
    if description["engine"] == "ligpargen":
        description = {**description, "charge_method": assignment.charge_method}
    return bind_model(description, hashes)


def catalog():
    """Enumerate current explicit models without loading optional chemistry engines."""
    models = [describe_model(f) for f in ("gaff", "gaff2", "opls", "pcff")]
    models += [
        describe_model("opls" if field.startswith("opls/") else field, profile=profile)
        for profile, field in PROFILE_FIELDS.items()
    ]
    models.append(describe_model("opls", model=PFPE_MODEL))
    return models


def dependencies(
    name,
    *,
    model=None,
    profile=None,
    backend=None,
    charge=None,
    field_dir=None,
    lammps="lmp",
    packmol="packmol",
    emc_root=None,
):
    """Read-only discovery; package availability and executable discovery are explicit."""
    description = describe_model(
        name,
        model=model,
        profile=profile,
        backend=backend,
        charge=charge,
        field_dir=field_dir,
    )
    modules = ["numpy", "rdkit"]
    if description["engine"] == "radonpy":
        modules += ["radonpy"]
        if charge in QM_CHARGES:
            modules += ["psi4"]
    if description["engine"] == "ligpargen":
        modules += ["ligpargen"]
    rows = []
    for module in modules:
        try:
            available = find_spec(module) is not None
        except (ImportError, ValueError):
            available = False
        rows.append(
            {
                "name": module,
                "kind": "python_module",
                "available": available,
                "needed_for": "assignment",
            }
        )
    if description["engine"] == "emc":
        try:
            from island.forcefields.emc import _installation

            _, binary = _installation(emc_root)
            available = binary.is_file() and os.access(binary, os.X_OK)
            diagnostic = str(binary)
        except (ImportError, OSError) as exc:
            available, diagnostic = False, str(exc)
        rows.append(
            {
                "name": "emc",
                "kind": "executable",
                "available": available,
                "path_or_diagnostic": diagnostic,
                "needed_for": "assignment",
            }
        )
    for label, command in (("lammps", lammps), ("packmol", packmol)):
        path = shutil.which(os.fspath(command))
        rows.append(
            {
                "name": label,
                "kind": "executable",
                "available": path is not None,
                "path_or_diagnostic": path or os.fspath(command),
                "needed_for": "simulation",
            }
        )
    return {
        "model": description,
        "dependencies": rows,
        "assignment_dependencies_found": all(
            r["available"] for r in rows if r["needed_for"] == "assignment"
        ),
        "simulation_dependencies_found": all(r["available"] for r in rows),
        "validation": "discovery_only; actual engine execution and chemical coverage require preflight",
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="command", required=True)
    sub.add_parser("list")
    for command in ("describe", "doctor"):
        parser = sub.add_parser(command)
        parser.add_argument("forcefield")
        parser.add_argument("--model")
        parser.add_argument("--profile")
        parser.add_argument("--backend")
        parser.add_argument("--charge")
        parser.add_argument("--field-dir", type=Path)
        if command == "doctor":
            parser.add_argument("--lammps", default="lmp")
            parser.add_argument("--packmol", default="packmol")
            parser.add_argument("--emc-root", type=Path)
    args = vars(cli.parse_args())
    command = args.pop("command")
    if command == "list":
        result = catalog()
    else:
        name = args.pop("forcefield")
        result = (dependencies if command == "doctor" else describe_model)(name, **args)
    print(json.dumps(result, indent=2, allow_nan=False))
    return int(command == "doctor" and not result["simulation_dependencies_found"])


if __name__ == "__main__":
    raise SystemExit(main())
