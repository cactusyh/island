"""Resumable fixed-prefix packing with an immutable attempt journal.

The recipe runner holds its run lock. Accepted inputs and every finished attempt
are separate checksummed checkpoints outside the disposable final packing stage.
Replaying the journal reconstructs both the active prefix and rollback budgets.
"""

import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.conformations.periodic_geometry import audit_periodic_geometry
from island.epoxy.dynamics import RigidPackingError, invoke, rigid_fit_witness

from .recipe import _build_chain, checkpoint, digest, write_json
from .recipe_chains import expand
from .recipe_packing import PackingGeometryError, assemble, verify_rigid_placement


class AttemptTiming:
    """Partition one live attempt; replay never changes stored measurements."""

    def __init__(self, root, name, work, first, end):
        self.root, self.name, self.work = root, name, work
        self.first, self.end = first, end
        self.phase = None
        self.started = time.monotonic()
        self.seconds = {}

    def enter(self, phase):
        now = time.monotonic()
        if self.phase is not None:
            self.seconds[self.phase] = now - self.started
        self.phase, self.started = phase, now
        if phase is not None:
            write_json(
                self.root / "current.json",
                {
                    "status": "running",
                    "stage": phase,
                    "attempt": self.name,
                    "first_chain": self.first + 1,
                    "last_chain": self.end,
                    "work_directory": self.work.relative_to(self.root).as_posix(),
                },
            )


def load(path):
    return json.loads(path.read_text())


def xyz_text(symbols, xyz):
    return (
        str(len(xyz))
        + "\n\n"
        + "".join(
            f"{s} {x:.12f} {y:.12f} {z:.12f}\n"
            for s, (x, y, z) in zip(symbols, xyz, strict=True)
        )
    )


def save_chain(work, mol, component, cfg, seed, seconds):
    xyz = mol.GetConformer().GetPositions()
    graph = Chem.Mol(mol)
    graph.RemoveAllConformers()
    (work / "molecule.json").write_text(Chem.MolsToJSON([graph]))
    np.save(work / "reference.npy", xyz)
    masses = np.array([a.GetMass() for a in mol.GetAtoms()])
    center = np.average(xyz, axis=0, weights=masses)
    spec = cfg.polymer_spec()
    write_json(
        work / "record.json",
        {
            "component": component,
            "architecture": cfg.architecture,
            "polymer": cfg.polymer,
            "dp": spec.degree_of_polymerization if spec else None,
            "sequence": list(spec.sequence) if spec else [],
            "conformer_seed": seed,
            "atoms": len(xyz),
            "build_seconds": seconds,
            "radius_of_gyration_A": float(
                np.sqrt(np.average(np.sum((xyz - center) ** 2, axis=1), weights=masses))
            ),
        },
    )


def read_chain(work):
    (mol,) = Chem.JSONToMols((work / "molecule.json").read_text())
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, position in enumerate(np.load(work / "reference.npy", allow_pickle=False)):
        conf.SetAtomPosition(i, position)
    mol.AddConformer(conf)
    return mol


def audit(chains, recipes, xyz, box, density, cfg, work):
    mol, site_map = assemble(chains, recipes)
    report = audit_periodic_geometry(
        mol,
        xyz,
        box,
        site_map=site_map,
        expected_density=density,
        vdw_scale=cfg.vdw_scale,
        max_reported_contacts=cfg.max_reported_contacts,
    )
    residual = verify_rigid_placement(chains, xyz)
    report.update(
        rigid_placement_max_error_A=residual, rigid_placement_tolerance_A=1e-5
    )
    if residual > 1e-5:
        report["reasons"].append("nonrigid_placement")
        report["status"] = "failed"
    write_json(work / "periodic-geometry.json", report)
    if report["status"] != "passed":
        raise PackingGeometryError(
            "Periodic packing geometry failed: " + ", ".join(report["reasons"])
        )
    return mol, site_map


def place(chains, prefix, box, seed, cfg, engine, work):
    """Run one fixed-prefix insertion; never accept identity or prefix changes."""
    margin = cfg.boundary_margin_A
    first = len(prefix)
    symbols = [a.GetSymbol() for m in chains for a in m.GetAtoms()]
    script = (
        f"filetype xyz\ntolerance 1.9\nseed {seed}\nnloop {cfg.loops_per_batch}\n"
        "output packed.xyz\npbc " + " ".join(map(str, box)) + "\n"
    )
    if cfg.packmol_disable_movebad:
        script = "disable_movebad\n" + script
    if first:
        (work / "prefix.xyz").write_text(xyz_text(symbols[:first], prefix))
        script += "structure prefix.xyz\n number 1\n fixed 0 0 0 0 0 0\nend structure\n"
    offset = 0
    witnesses = []
    for i, mol in enumerate(chains):
        offset += mol.GetNumAtoms()
        if offset <= first:
            continue
        xyz = mol.GetConformer().GetPositions()
        (work / f"monomer{i}.xyz").write_text(
            xyz_text([a.GetSymbol() for a in mol.GetAtoms()], xyz)
        )
        script += (
            f"structure monomer{i}.xyz\n number 1\n inside box {margin} {margin} {margin} "
            + " ".join(str(v - margin) for v in box)
            + "\nend structure\n"
        )
        witness = rigid_fit_witness(mol, float(box.min()) - 2 * margin)
        if witness:
            witnesses.append({"chain": i + 1, **witness})
    (work / "pack.in").write_text(script)
    if witnesses:
        write_json(work / "rigid-fit.json", witnesses)
        raise RigidPackingError("New conformers cannot fit within the insertion region")
    with (work / "pack.in").open() as inp:
        invoke(
            engine,
            [],
            work,
            "pack.log",
            inp,
            timeout=cfg.packmol_timeout_seconds,
            isolate=True,
        )
    if "Success!" not in (work / "pack.log").read_text():
        raise PackingGeometryError("PACKMOL exhausted iterations without success")
    lines = (work / "packed.xyz").read_text().splitlines()
    rows = [line.split() for line in lines[2:]]
    if (
        not lines
        or int(lines[0]) != len(symbols)
        or [r[0] for r in rows] != symbols
        or any(len(r) != 4 for r in rows)
    ):
        raise ValueError("PACKMOL atom count/order changed")
    xyz = np.array([r[1:] for r in rows], float)
    if xyz.shape != (len(symbols), 3) or not np.isfinite(xyz).all():
        raise ValueError("PACKMOL returned invalid coordinates")
    if not np.allclose(xyz[:first], prefix, rtol=0, atol=1e-6):
        raise ValueError("PACKMOL changed fixed prefix coordinates")
    return xyz


def failure(exc, work, building):
    from island.exceptions import ConformationGenerationError

    if isinstance(exc, KeyboardInterrupt):
        return "interrupted", True
    if building:
        return (
            ("conformation_budget", True)
            if isinstance(exc, ConformationGenerationError)
            else ("chain_build_error", False)
        )
    if isinstance(exc, RigidPackingError):
        return "rigid_box_infeasible", True
    if isinstance(exc, subprocess.TimeoutExpired):
        return "packing_timeout", True
    if isinstance(exc, PackingGeometryError):
        report = work / "periodic-geometry.json"
        if report.exists():
            category = (
                "periodic_self_contact"
                if load(report)["contact_counts"]["self_image"]
                else "geometry_conflict"
            )
            return category, True
        return "optimizer_iteration_budget", True
    log = work / "pack.log"
    if (
        isinstance(exc, RuntimeError)
        and log.exists()
        and any(
            token in log.read_text()
            for token in (
                "unable to put the molecules",
                "ENDED WITHOUT PERFECT PACKING",
            )
        )
    ):
        return "optimizer_iteration_budget", True
    return (
        "packing_input_or_identity"
        if isinstance(exc, ValueError)
        else "packing_engine_error"
    ), False


def prepare(recipe, root, engine, *, chain_builder=None):
    """Resume the immutable journal, retaining failures and rolled-back batches.

    A hard-killed, uncommitted attempt is never accepted. Its scratch directory
    remains evidence; restarting spends the reserved attempt rather than silently
    granting another native invocation. Finished checkpoints replay without work.
    """
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    cfg = recipe.packing
    recipes = expand(recipe)
    builder = chain_builder or _build_chain
    executable = shutil.which(str(engine))
    if executable is None:
        raise FileNotFoundError(engine)
    engine = str(Path(executable).resolve())
    payload = recipe.payload()
    if recipe.forcefield.field_dir:
        # Match the public runner's saved recipe so loading recipe.json after
        # relocation does not turn a relative/absolute spelling into a mismatch.
        payload["forcefield"]["field_dir"] = str(
            Path(recipe.forcefield.field_dir).resolve()
        )
    contract = {
        "schema": 1,
        "recipe": payload,
        "engine_sha256": digest(Path(engine)),
    }
    with checkpoint(root, "binding") as (work, exists):
        if exists:
            if load(work / "binding.json") != contract:
                raise ValueError("Staged packing binding differs from saved state")
        else:
            write_json(work / "binding.json", contract)
    inputs = root / "inputs"
    inputs.mkdir(exist_ok=True)
    initial = []
    for i, (component, spec) in enumerate(recipes):
        name = f"chain-{i + 1:05d}"
        with checkpoint(inputs, name) as (work, exists):
            if not exists:
                write_json(
                    root / "current.json",
                    {
                        "status": "running",
                        "stage": "initial_chain_build",
                        "chain": i + 1,
                        "total_chains": len(recipes),
                        "work_directory": work.relative_to(root).as_posix(),
                    },
                )
                start = time.monotonic()
                mol = builder(
                    spec, work, conformer_seed=spec.seed, random_coordinates=False
                )
                save_chain(
                    work, mol, component, spec, spec.seed, time.monotonic() - start
                )
        initial.append(read_chain(inputs / name))
    masses = np.array([sum(a.GetMass() for a in m.GetAtoms()) for m in initial])
    box = np.full(3, (masses.sum() / (0.602214076 * recipe.density_g_cm3)) ** (1 / 3))
    if np.any(box <= 2 * cfg.boundary_margin_A):
        raise ValueError("Boundary margin consumes the packing region")
    journals = root / "attempts"
    journals.mkdir(exist_ok=True)
    active, history, rollbacks = [], [], []
    chains, chain_paths = [], []
    xyz = np.empty((0, 3))
    failures, number = 0, 0
    while len(chains) < len(recipes):
        first, end = len(chains), min(len(chains) + cfg.batch_chains, len(recipes))
        name = f"attempt-{number:05d}"
        seed = (recipe.seed + 104729 * number - 1) % 900_000_000 + 1
        parent = active[-1]["checkpoint_sha256"] if active else None
        rebuild = failures > 0 or bool(rollbacks)
        attempt_contract = {
            "first_chain": first + 1,
            "last_chain": end,
            "parent_checkpoint_sha256": parent,
            "packing_seed": seed,
            "rebuild_conformers": rebuild,
        }
        # A reservation survives SIGKILL even before an attempt checkpoint commits.
        reservation = journals / (name + ".reserved.json")
        unfinished = reservation.exists() and not (journals / name).exists()
        if reservation.exists():
            if load(reservation) != attempt_contract:
                raise ValueError("Staged attempt reservation differs from journal")
        else:
            write_json(reservation, attempt_contract)
        interrupted = None
        with checkpoint(journals, name) as (work, exists):
            if not exists:
                write_json(work / "attempt.json", attempt_contract)
                if unfinished:
                    result = {
                        "status": "failed",
                        "category": "uncommitted_interruption",
                        "retryable": True,
                        "seconds": 0.0,
                    }
                else:
                    start = time.monotonic()
                    building = True
                    timing = AttemptTiming(root, name, work, first, end)
                    timing.enter("chain_preparation")
                    try:
                        added = []
                        for i in range(first, end):
                            chain_work = work / f"chain-{i + 1:05d}"
                            component, spec = recipes[i]
                            if rebuild:
                                chain_work.mkdir()
                                conformer_seed = (
                                    spec.seed + 15485863 * (number + 1) - 1
                                ) % 900_000_000 + 1
                                before = time.monotonic()
                                mol = builder(
                                    spec,
                                    chain_work,
                                    conformer_seed=conformer_seed,
                                    random_coordinates=True,
                                )
                                save_chain(
                                    chain_work,
                                    mol,
                                    component,
                                    spec,
                                    conformer_seed,
                                    time.monotonic() - before,
                                )
                            else:
                                shutil.copytree(inputs / chain_work.name, chain_work)
                                mol = initial[i]
                            added.append(mol)
                        building = False
                        current = chains + added
                        timing.enter("placement")
                        placed = place(current, xyz, box, seed, cfg, engine, work)
                        timing.enter("geometry_audit")
                        audit(
                            current,
                            recipes[:end],
                            placed,
                            box,
                            float(
                                recipe.density_g_cm3 * masses[:end].sum() / masses.sum()
                            ),
                            cfg,
                            work,
                        )
                        timing.enter("serialization")
                        np.savez(work / "coordinates.npz", xyz=placed, box=box)
                        result = {
                            "status": "accepted",
                            "seconds": time.monotonic() - start,
                        }
                    except (Exception, KeyboardInterrupt) as exc:  # noqa: BLE001 - persist terminal diagnostics too
                        category, retryable = failure(exc, work, building)
                        result = {
                            "status": "failed",
                            "category": category,
                            "retryable": retryable,
                            "error_type": type(exc).__name__,
                            "error": str(exc),
                            "seconds": time.monotonic() - start,
                        }
                        if isinstance(exc, KeyboardInterrupt):
                            interrupted = exc
                    finally:
                        timing.enter(None)
                    result["phase_seconds"] = timing.seconds
                    result["seconds"] = time.monotonic() - start
                write_json(work / "result.json", result)
        work = journals / name
        if load(work / "attempt.json") != attempt_contract:
            raise ValueError("Staged attempt parent/order differs from journal")
        result = load(work / "result.json")
        entry = {
            "directory": name,
            **attempt_contract,
            **result,
            "checkpoint_sha256": digest(work / "checkpoint.json"),
        }
        history.append(entry)
        number += 1
        write_json(
            root / "current.json",
            {
                "status": result["status"],
                "attempt": name,
                "first_chain": first + 1,
                "last_chain": end,
                "work_directory": work.relative_to(root).as_posix(),
            },
        )
        if interrupted is not None:
            raise interrupted
        if result["status"] == "accepted":
            active.append(entry)
            for i in range(first, end):
                path = work / f"chain-{i + 1:05d}"
                chains.append(read_chain(path))
                chain_paths.append(path)
            with np.load(work / "coordinates.npz", allow_pickle=False) as coordinates:
                xyz = coordinates["xyz"]
            failures = 0
        else:
            if not result["retryable"]:
                raise RuntimeError(
                    f"Staged packing stopped: {result['category']}: {result.get('error', '')}"
                )
            failures += 1
            if failures >= cfg.max_attempts:
                if not active or len(rollbacks) >= cfg.max_rollbacks:
                    write_json(
                        root / "progress.json",
                        {
                            "status": "exhausted",
                            "attempts": history,
                            "active": active,
                            "rollbacks": rollbacks,
                        },
                    )
                    raise PackingGeometryError(
                        "Staged packing retry/rollback budget exhausted"
                    )
                removed = active[-cfg.rollback_batches :]
                del active[-cfg.rollback_batches :]
                rollbacks.append(
                    {
                        "after_attempt": name,
                        "removed": [r["directory"] for r in removed],
                    }
                )
                keep = active[-1]["last_chain"] if active else 0
                chains, chain_paths = chains[:keep], chain_paths[:keep]
                if keep:
                    with np.load(
                        journals / active[-1]["directory"] / "coordinates.npz",
                        allow_pickle=False,
                    ) as coordinates:
                        xyz = coordinates["xyz"]
                else:
                    xyz = np.empty((0, 3))
                failures = 0
        write_json(
            root / "progress.json",
            {
                "status": "running",
                "attempts": history,
                "active": active,
                "rollbacks": rollbacks,
            },
        )
    with checkpoint(root, "complete") as (work, exists):
        if exists:
            saved = load(work / "staged-packing.json")
            if (
                saved["active"] != active
                or saved["rollbacks"] != rollbacks
                or load(work / "packing-attempts.json") != history
            ):
                raise ValueError("Completed packing differs from the replayed journal")
        else:
            mol, site_map = audit(
                chains, recipes, xyz, box, recipe.density_g_cm3, cfg, work
            )
            (work / "molecule.json").write_text(Chem.MolsToJSON([mol]))
            np.savez(work / "coordinates.npz", xyz=xyz, box=box)
            write_json(work / "site-map.json", site_map)
            write_json(
                work / "chains.json",
                [
                    {"chain": i + 1, **load(path / "record.json")}
                    for i, path in enumerate(chain_paths)
                ],
            )
            write_json(work / "packing-attempts.json", history)
            write_json(
                work / "staged-packing.json",
                {
                    "strategy": "staged",
                    "active": active,
                    "rollbacks": rollbacks,
                    "insertion_order": list(range(1, len(chains) + 1)),
                },
            )
            write_json(
                work / "packing-statistics.json",
                {
                    "chains": len(chains),
                    "atoms": len(xyz),
                    "box_A": box.tolist(),
                    "independent_conformers": True,
                    "attempt_seconds": sum(r["seconds"] for r in history),
                },
            )
            last = journals / active[-1]["directory"]
            for filename in ("pack.in", "pack.log", "packed.xyz"):
                shutil.copyfile(last / filename, work / filename)
            shutil.copyfile(chain_paths[0] / "chain.json", work / "chain.json")
            (work / "monomer0.xyz").write_text(
                xyz_text(
                    [a.GetSymbol() for a in chains[0].GetAtoms()],
                    chains[0].GetConformer().GetPositions(),
                )
            )
    write_json(
        root / "progress.json",
        {
            "status": "completed",
            "attempts": history,
            "active": active,
            "rollbacks": rollbacks,
        },
    )
    write_json(root / "current.json", {"status": "completed", "stage": "packing"})


def export(root, out):
    """Snapshot the journal into the final recipe checkpoint for relocation."""
    # The caller has just replayed and verified all referenced checkpoints.
    shutil.copytree(root, out / "staged-state")
    for path in (root / "complete").iterdir():
        if path.name != "checkpoint.json":
            shutil.copyfile(path, out / path.name)
