"""Shared model selection, assignment options and source-bound execution settings."""

import json
from dataclasses import asdict
from hashlib import sha256

from island.forcefields.models import bind_model, describe_model
from island.forcefields.radonpy import FAMILIES


def description(ff):
    return describe_model(
        ff.name,
        profile=ff.profile,
        backend=ff.backend,
        charge=ff.charge,
        field_dir=ff.field_dir,
        fragment_radius=ff.fragment_radius,
    )


def assignment_options(ff, field_dir, *, directory, timeout=None):
    """Use the same native arguments for preflight and packed-graph assignment."""
    if ff.name in FAMILIES:
        return {"charge": ff.charge}
    if ff.backend == "pfpe":
        return {"backend": "pfpe"}
    options = {"field_dir": field_dir}
    if ff.backend == "fragments":
        options.update(
            backend="opls-fragments",
            directory=directory,
            radius=ff.fragment_radius or 11,
        )
    if timeout is not None:
        options["backend_timeout"] = timeout
    return options


def execution_binding(ff, hashes, md, *, legacy=False, compression=None):
    """Bind effective settings, preserving the solver used by historical runs."""
    model = bind_model(description(ff), hashes)
    numerics = asdict(md)
    for name in ("minimization", "preparation"):
        if getattr(md, name) is None:
            numerics.pop(name)
    # Preserve historical single-thread execution identities and resumability.
    if md.lammps_threads == 1:
        numerics.pop("lammps_threads")
    numerics["kspace_accuracy"] = (
        md.kspace_accuracy
        if md.kspace_accuracy is not None
        else 1e-5
        if legacy
        else model["default_pppm_accuracy"]
    )
    numerics.update(
        units="real",
        atom_style="full",
        integrator="verlet",
        thermostat_damping_fs=100,
        barostat_damping_fs=1000,
        scope="post_assignment_recipe_segments",
    )
    result = {"schema": 1, "model": model, "numerics": numerics}
    if compression is not None:
        result["compression"] = compression.payload()
    result["identity_sha256"] = sha256(
        json.dumps(result, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    return result


def load_execution(source):
    """Read an optional J155 field binding; older inputs use historical defaults."""
    path = source.parent / "field/execution.json"
    if not path.exists():
        return None
    result = json.loads(path.read_text())
    unsigned = {k: v for k, v in result.items() if k != "identity_sha256"}
    actual = sha256(
        json.dumps(unsigned, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    if actual != result.get("identity_sha256"):
        raise ValueError("Recipe execution binding checksum changed")
    return result
