"""Deterministic per-chain recipes and independently embedded mixture packing."""

import shutil
import subprocess
import time
from copy import deepcopy
from dataclasses import replace

import numpy as np

from .recipe_config import positive


def weighted(rng, values, weights, count):
    if (
        not values
        or len(values) != len(weights)
        or any(
            type(p) not in (int, float) or not np.isfinite(p) or p <= 0 for p in weights
        )
    ):
        raise ValueError(
            "Distribution values and positive finite probabilities must align"
        )
    if not np.isclose(sum(weights), 1, atol=1e-10, rtol=0):
        raise ValueError("Distribution probabilities must sum to one")
    return rng.choice(values, size=count, p=weights).tolist()


def expand(recipe):
    """Resolve every DP and sequence before embedding; never modify caller input."""
    if recipe.components is None:
        return [
            (
                "polymer",
                replace(
                    recipe,
                    chains=1,
                    seed=(recipe.seed + 104729 * i - 1) % 900_000_000 + 1,
                ),
            )
            for i in range(recipe.chains)
        ]
    if not recipe.components:
        raise ValueError("Mixture requires at least one component")
    rows, names = [], set()
    rng = np.random.default_rng(recipe.seed)
    for component in recipe.components:
        data = deepcopy(component)
        name = data.pop("name")
        if not isinstance(name, str) or not name or name in names:
            raise ValueError("Component names must be unique nonempty strings")
        names.add(name)
        architecture = data.pop("architecture", "homopolymer")
        if architecture not in (
            "homopolymer",
            "block",
            "branched",
            "star",
            "comb",
            "copolymer",
            "molecule",
        ):
            raise ValueError("Mixture components must be finite-chain architectures")
        polymer = data.pop("polymer")
        lengths = data.pop("lengths", None)
        distribution = data.pop("length_distribution", None)
        sequence_probabilities = data.pop("sequence_probabilities", None)
        if architecture == "molecule" and any(
            v is not None for v in (lengths, distribution, sequence_probabilities)
        ):
            raise ValueError(
                "Molecules cannot have chain length or sequence distributions"
            )
        count = data.pop("chains", len(lengths) if lengths is not None else 1)
        positive(count, "component chains", integer=True)
        if data:
            raise ValueError("Unknown component options: " + ", ".join(data))
        if lengths is not None and distribution is not None:
            raise ValueError("Choose explicit lengths or a length distribution")
        if lengths is not None or distribution is not None:
            if any(k in polymer for k in ("dp", "blocks", "sequence")):
                raise ValueError(
                    "Length distribution replaces polymer dp/blocks/sequence"
                )
            if distribution is not None:
                if set(distribution) != {"values", "probabilities"}:
                    raise ValueError(
                        "Length distribution requires values and probabilities"
                    )
                for dp in distribution["values"]:
                    positive(dp, "DP", integer=True)
                lengths = weighted(
                    rng, distribution["values"], distribution["probabilities"], count
                )
            if len(lengths) != count:
                raise ValueError("Explicit lengths must match component chain count")
            for dp in lengths:
                positive(dp, "DP", integer=True)
        else:
            lengths = [None] * count
        for dp in lengths:
            chain = deepcopy(polymer)
            if dp is not None:
                chain["dp"] = dp
            if sequence_probabilities is not None:
                if (
                    architecture != "copolymer"
                    or "blocks" in chain
                    or "sequence" in chain
                ):
                    raise ValueError(
                        "Sequence probabilities require a copolymer with dp"
                    )
                labels = list(chain["repeat_units"])
                if set(sequence_probabilities) != set(labels):
                    raise ValueError("Sequence probabilities must cover every repeat")
                chain["sequence"] = weighted(
                    rng,
                    labels,
                    [sequence_probabilities[k] for k in labels],
                    chain.pop("dp"),
                )
            seed = (recipe.seed + 104729 * len(rows) - 1) % 900_000_000 + 1
            rows.append(
                (
                    name,
                    replace(
                        recipe,
                        architecture=architecture,
                        components=None,
                        polymer=chain,
                        chains=1,
                        seed=seed,
                    ),
                )
            )
    return rows


def pack_chains(recipe, out, packmol, *, chain_builder=None):
    from rdkit import Chem

    from island.epoxy.dynamics import RigidPackingError, pack

    from .recipe import _build_chain, write_json
    from .recipe_packing import PackingGeometryError, assemble, verify_rigid_placement

    build_chain = _build_chain if chain_builder is None else chain_builder
    recipes = expand(recipe)
    attempts = []
    started = time.monotonic()
    maximum = recipe.packing.max_attempts if recipe.packing else 4
    for attempt in range(maximum):
        trial = out / f"attempt-{attempt:03d}"
        trial.mkdir()
        chains, chain_records = [], []
        for i, (component, cfg) in enumerate(recipes):
            work = trial / f"chain-{i + 1:05d}"
            work.mkdir()
            seed = (cfg.seed + 15485863 * attempt - 1) % 900_000_000 + 1
            before = time.monotonic()
            if recipe.packing:
                write_json(
                    out / "packing-progress.json",
                    {"stage": "chain_build", "attempt": attempt, "chain": i + 1},
                )
            try:
                mol = build_chain(
                    cfg, work, random_coordinates=attempt > 0, conformer_seed=seed
                )
            except Exception as exc:
                if recipe.packing:
                    from island.exceptions import ConformationGenerationError

                    attempts.append(
                        {
                            "directory": trial.name,
                            "status": "failed",
                            "category": "conformation_budget"
                            if isinstance(exc, ConformationGenerationError)
                            else "chain_build_error",
                            "error_type": type(exc).__name__,
                            "error": str(exc),
                        }
                    )
                    write_json(out / "packing-attempts.json", attempts)
                raise
            chains.append(mol)
            xyz = mol.GetConformer().GetPositions()
            masses = np.array([a.GetMass() for a in mol.GetAtoms()])
            center = np.average(xyz, axis=0, weights=masses)
            spec = cfg.polymer_spec()
            chain_records.append(
                {
                    "chain": i + 1,
                    "component": component,
                    "architecture": cfg.architecture,
                    "polymer": cfg.polymer,
                    "dp": spec.degree_of_polymerization if spec else None,
                    "sequence": list(spec.sequence) if spec else [],
                    "conformer_seed": seed,
                    "atoms": mol.GetNumAtoms(),
                    "build_seconds": time.monotonic() - before,
                    "radius_of_gyration_A": float(
                        np.sqrt(
                            np.average(
                                np.sum((xyz - center) ** 2, axis=1), weights=masses
                            )
                        )
                    ),
                }
            )
        if recipe.packing:
            write_json(trial / "chains.json", chain_records)
        record = {
            "directory": trial.name,
            "conformer_seeds": [r["conformer_seed"] for r in chain_records],
            "random_coordinates": attempt > 0,
            "packing_seed": recipe.seed,
            "density_g_cm3": recipe.density_g_cm3,
        }
        try:
            if recipe.packing:
                write_json(
                    out / "packing-progress.json",
                    {"stage": "packing", "attempt": attempt},
                )
            before = time.monotonic()
            xyz, box = pack(
                chains,
                [1] * len(chains),
                recipe.density_g_cm3,
                recipe.seed,
                packmol,
                trial,
                **(
                    {
                        "timeout": recipe.packing.packmol_timeout_seconds,
                        "check_rigid_fit": True,
                        "disable_movebad": recipe.packing.packmol_disable_movebad,
                    }
                    if recipe.packing
                    else {}
                ),
            )
            record["packmol_seconds"] = time.monotonic() - before
            if recipe.packing:
                write_json(
                    out / "packing-progress.json",
                    {"stage": "periodic_geometry", "attempt": attempt},
                )
                before = time.monotonic()
                from island.conformations.periodic_geometry import (
                    audit_periodic_geometry,
                )

                mol, site_map = assemble(chains, recipes)
                report = audit_periodic_geometry(
                    mol,
                    xyz,
                    box,
                    site_map=site_map,
                    expected_density=recipe.density_g_cm3,
                    vdw_scale=recipe.packing.vdw_scale,
                    max_reported_contacts=recipe.packing.max_reported_contacts,
                )
                residual = verify_rigid_placement(chains, xyz)
                report["rigid_placement_max_error_A"] = residual
                report["rigid_placement_tolerance_A"] = 1e-5
                if residual > report["rigid_placement_tolerance_A"]:
                    report["reasons"].append("nonrigid_placement")
                    report["status"] = "failed"
                record["geometry_seconds"] = time.monotonic() - before
                write_json(trial / "periodic-geometry.json", report)
                if report["status"] != "passed":
                    record["category"] = (
                        "periodic_self_contact"
                        if report["contact_counts"]["self_image"]
                        else "geometry_conflict"
                    )
                    raise PackingGeometryError(
                        "Periodic packing geometry failed: "
                        + ", ".join(report["reasons"])
                    )
        except (
            RuntimeError,
            ValueError,
            OSError,
            subprocess.TimeoutExpired,
            KeyboardInterrupt,
        ) as exc:
            record["status"] = (
                "interrupted" if isinstance(exc, KeyboardInterrupt) else "failed"
            )
            record["error_type"], record["error"] = type(exc).__name__, str(exc)
            record.setdefault("packmol_seconds", time.monotonic() - before)
            if isinstance(exc, subprocess.TimeoutExpired):
                record["category"] = "packing_timeout"
            elif isinstance(exc, RigidPackingError):
                record.update(category="rigid_box_infeasible", packmol_seconds=0.0)
            elif isinstance(exc, KeyboardInterrupt):
                record["category"] = "packing_interrupted"
            attempts.append(record)
            log = trial / "pack.log"
            text = log.read_text() if log.exists() else ""
            retryable = isinstance(
                exc,
                (PackingGeometryError, RigidPackingError, subprocess.TimeoutExpired),
            ) or (
                isinstance(exc, RuntimeError)
                and any(
                    s in text
                    for s in (
                        "unable to put the molecules",
                        "ENDED WITHOUT PERFECT PACKING",
                    )
                )
            )
            record.setdefault(
                "category",
                "packing_input_or_identity"
                if isinstance(exc, ValueError)
                else "packing_tolerance"
                if retryable
                else "packing_engine_error",
            )
            write_json(out / "packing-attempts.json", attempts)
            if attempt == maximum - 1 or not retryable:
                raise
        else:
            record["status"] = "completed"
            attempts.append(record)
            write_json(out / "packing-attempts.json", attempts)
            for name in ("pack.in", "pack.log", "packed.xyz"):
                shutil.copyfile(trial / name, out / name)
            # Retain the historical first-chain artifact, plus all per-chain graphs.
            shutil.copyfile(trial / "chain-00001/chain.json", out / "chain.json")
            shutil.copyfile(trial / "monomer0.xyz", out / "monomer0.xyz")
            if recipe.packing:
                shutil.copyfile(
                    trial / "periodic-geometry.json", out / "periodic-geometry.json"
                )
            break
    if not recipe.packing:
        mol, site_map = assemble(chains, recipes)
    before = time.monotonic()
    (out / "molecule.json").write_text(Chem.MolsToJSON([mol]))
    np.savez(out / "coordinates.npz", xyz=xyz, box=box)
    write_json(out / "site-map.json", site_map)
    serialization_seconds = time.monotonic() - before
    if recipe.packing:
        write_json(
            out / "packing-progress.json", {"stage": "completed", "attempt": attempt}
        )
    write_json(out / "chains.json", chain_records)
    write_json(
        out / "packing-statistics.json",
        {
            "chains": len(chains),
            "atoms": len(xyz),
            "seconds": time.monotonic() - started,
            "box_A": box.tolist(),
            "independent_conformers": True,
            **(
                {"serialization_seconds": serialization_seconds}
                if recipe.packing
                else {}
            ),
        },
    )
