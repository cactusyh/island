"""Explicit preparation budgets and readiness, distinct from equilibration."""

import json
from dataclasses import asdict, dataclass, field
from math import isfinite

import numpy as np

from island.analysis.equilibration import EquilibrationPolicy, series


def positive(value, name, *, integer=False, zero=False):
    if (
        type(value) not in (int, float)
        or not isfinite(value)
        or value < 0
        or (not zero and value == 0)
        or (integer and type(value) is not int)
    ):
        raise ValueError(f"Invalid preparation setting: {name}")


@dataclass(frozen=True)
class RecipeMinimization:
    style: str = "cg"
    dmax_A: float = 0.08
    energy_tolerance: float = 1e-7
    force_tolerance_kcal_mol_A: float = 1e-5
    max_iterations: int = 2000
    max_evaluations: int = 10000
    require_force_convergence: bool = False

    def __post_init__(self):
        if self.style not in ("cg", "sd"):
            raise ValueError("Minimization style must be cg or sd")
        positive(self.dmax_A, "dmax_A")
        for name in ("energy_tolerance", "force_tolerance_kcal_mol_A"):
            positive(getattr(self, name), name, zero=True)
        if self.energy_tolerance == self.force_tolerance_kcal_mol_A == 0:
            raise ValueError("At least one minimization tolerance must be positive")
        for name in ("max_iterations", "max_evaluations"):
            positive(getattr(self, name), name, integer=True)
        if type(self.require_force_convergence) is not bool:
            raise ValueError("require_force_convergence must be boolean")
        if self.require_force_convergence and self.force_tolerance_kcal_mol_A == 0:
            raise ValueError("Force convergence requires a positive force tolerance")

    def commands(self):
        commands = (
            f"min_style {self.style}\nmin_modify dmax {self.dmax_A:.16g} norm two\n"
            f"minimize {self.energy_tolerance:.16g} {self.force_tolerance_kcal_mol_A:.16g} "
            f"{self.max_iterations} {self.max_evaluations}\n"
            "write_dump all custom minimized.dump id x y z vx vy vz fx fy fz modify sort id format float %.16g"
        )
        if self.require_force_convergence:
            commands += f'\nif "$(fnorm:%.16g) > {self.force_tolerance_kcal_mol_A:.16g}" then "quit 42"'
        return commands


@dataclass(frozen=True)
class RecipePreparation:
    initial_hold_steps: int = 0
    compression_hold_steps: int = 0
    window_samples: int = 20
    temperature_tolerance_k: float = 15.0
    require_temperature: bool = True
    stationarity_policy: dict = field(default_factory=dict)

    def __post_init__(self):
        for name in ("initial_hold_steps", "compression_hold_steps"):
            positive(getattr(self, name), name, integer=True, zero=True)
        if not (self.initial_hold_steps or self.compression_hold_steps):
            raise ValueError("Preparation requires at least one hold")
        positive(self.window_samples, "window_samples", integer=True)
        if self.window_samples < 2:
            raise ValueError("Temperature window requires at least two samples")
        positive(self.temperature_tolerance_k, "temperature_tolerance_k")
        if type(self.require_temperature) is not bool:
            raise ValueError("require_temperature must be boolean")
        object.__setattr__(
            self,
            "stationarity_policy",
            asdict(EquilibrationPolicy(**self.stationarity_policy)),
        )


class PreparationNotReady(Exception):
    def __init__(self, stage, assessment):
        super().__init__("Preparation temperature window did not pass: " + stage)
        self.stage = stage
        self.assessment = assessment


def assess(samples, cfg, md, steps):
    expected = np.arange(0, steps + 1, md.sample_every)
    if (
        samples.shape != (len(expected), 6)
        or not np.isfinite(samples).all()
        or not np.array_equal(samples[:, 0], expected)
    ):
        raise ValueError("Missing or nonfinite hold thermo samples")
    if not np.allclose(samples[:, 5], samples[0, 5], rtol=1e-12, atol=1e-9):
        raise ValueError("A preparation hold changed volume")
    retained = samples[1:]  # the restart endpoint is not a new MD observation
    window = retained[-cfg.window_samples :, 1]
    enough = len(window) == cfg.window_samples
    average = float(np.mean(window)) if len(window) else None
    error = abs(average - md.temperature_k) if average is not None else None
    temperature_passed = enough and error <= cfg.temperature_tolerance_k
    policy = EquilibrationPolicy(**cfg.stationarity_policy)
    metrics = {
        key: series(retained[:, column], policy)
        for key, column in (("temperature", 1), ("potential", 2))
    }
    return {
        "advance_allowed": bool(temperature_passed or not cfg.require_temperature),
        "temperature_window_passed": bool(temperature_passed),
        "temperature_gate_required": cfg.require_temperature,
        "window_samples": len(window),
        "required_window_samples": cfg.window_samples,
        "window_mean_temperature_k": average,
        "temperature_error_k": error,
        "temperature_tolerance_k": cfg.temperature_tolerance_k,
        "stop_reason": "temperature_window_passed"
        if temperature_passed
        else "hold_budget_exhausted",
        "stationarity": metrics,
        "stationarity_passed": all(r["status"] == "ok" for r in metrics.values()),
        "equilibrium": "unmeasured",
        "physical_validation": "unmeasured",
        "scope": "fixed-density preparation; temperature readiness does not certify equilibrium",
    }


def hold(root, recipe, source, lammps, audit, name, steps):
    from .recipe import checkpoint, digest, write_json
    from .recipe_md import run_segment

    parent_hash = digest(source / "checkpoint.json")
    with checkpoint(root, name) as (work, exists):
        if not exists:
            run_segment(
                source, work, recipe.md, steps, "nvt", recipe.seed, lammps, restart=True
            )
            audit(work)
            report = assess(
                np.loadtxt(work / "thermo.dat", ndmin=2),
                recipe.md.preparation,
                recipe.md,
                steps,
            )
            write_json(
                work / "preparation.json",
                {"parent_checkpoint_sha256": parent_hash, "assessment": report},
            )
        stored = json.loads((work / "preparation.json").read_text())
        report = assess(
            np.loadtxt(work / "thermo.dat", ndmin=2),
            recipe.md.preparation,
            recipe.md,
            steps,
        )
        if stored != {"parent_checkpoint_sha256": parent_hash, "assessment": report}:
            raise ValueError("Preparation parent or assessment changed")
    source = root / name
    if not report["advance_allowed"]:
        raise PreparationNotReady(name, report)
    result = json.loads((source / "result.json").read_text())
    return source, result


def minimization_record(work, cfg, *, engine_completed):
    """Keep stopping reason and distinguish component, atom and system force norms."""
    import re

    from island.epoxy.dynamics import last_frame

    from .recipe import digest, write_json

    log = work / "screen.log"
    text = log.read_text() if log.exists() else ""
    reasons = re.findall(r"Stopping criterion = ([^\n]+)", text)
    counts = re.findall(r"Iterations, force evaluations =\s+(\d+)\s+(\d+)", text)
    record = {
        "settings": asdict(cfg),
        "force_tolerance_norm": "system_two_norm",
        "engine_completed": engine_completed,
        "stopping_criterion": reasons[0].strip() if len(reasons) == 1 else None,
        "iterations": int(counts[0][0]) if len(counts) == 1 else None,
        "force_evaluations": int(counts[0][1]) if len(counts) == 1 else None,
        "complete": False,
        "force_tolerance_reached": False,
        "log_sha256": digest(log) if log.exists() else None,
    }
    dump = work / "minimized.dump"
    if dump.exists():
        _, _, _, _, forces = last_frame(dump)
        norm = float(np.linalg.norm(forces))
        record.update(
            complete=len(reasons) == 1 and len(counts) == 1,
            particles=len(forces),
            rms_atomic_force_kcal_mol_A=norm / float(np.sqrt(len(forces))),
            rms_force_component_kcal_mol_A=norm / float(np.sqrt(forces.size)),
            maximum_force_component_kcal_mol_A=float(np.max(np.abs(forces))),
            maximum_atomic_force_norm_kcal_mol_A=float(
                np.max(np.linalg.norm(forces, axis=1))
            ),
            system_force_two_norm_kcal_mol_A=norm,
            force_tolerance_reached=cfg.force_tolerance_kcal_mol_A > 0
            and norm <= cfg.force_tolerance_kcal_mol_A,
            minimized_dump_sha256=digest(dump),
        )
    write_json(work / "minimization.json", record)
    return record
