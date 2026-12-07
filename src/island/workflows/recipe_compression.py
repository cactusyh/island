"""Density ramps for finite, explicitly mapped polymer boxes."""

import json
import math
from dataclasses import dataclass
from itertools import pairwise

import numpy as np


@dataclass(frozen=True)
class RecipeCompression:
    density_targets_g_cm3: tuple[float, ...]
    steps_per_stage: int

    def __post_init__(self):
        values = self.density_targets_g_cm3
        if (
            not isinstance(values, (tuple, list))
            or not values
            or any(
                type(v) not in (int, float) or not math.isfinite(v) or v <= 0
                for v in values
            )
            or any(a >= b for a, b in pairwise(values))
        ):
            raise ValueError(
                "Compression requires positive, finite, increasing density targets"
            )
        if type(self.steps_per_stage) is not int or self.steps_per_stage < 1:
            raise ValueError("Compression steps_per_stage must be a positive integer")
        object.__setattr__(self, "density_targets_g_cm3", tuple(values))

    def payload(self):
        return {
            "density_targets_g_cm3": list(self.density_targets_g_cm3),
            "steps_per_stage": self.steps_per_stage,
        }


def site_order(site_groups, n):
    """Return source site IDs in native atom order, requiring a full bijection."""
    if set(site_groups) != {str(i) for i in range(1, n + 1)}:
        raise ValueError("Compression requires one native atom per graph site")
    groups = [site_groups[str(i)] for i in range(1, n + 1)]
    if any(len(group) != 1 or type(group[0]) is not int for group in groups):
        raise ValueError("Compression requires one native atom per graph site")
    order = np.array([group[0] for group in groups])
    if set(order) != set(range(1, n + 1)):
        raise ValueError("Compression site mapping is not a bijection")
    return order - 1


def endpoint_auditor(root, assignment, packing):
    """Check LAMMPS endpoints against the original graph and stable site map."""
    from rdkit import Chem

    from island.conformations.periodic_geometry import audit_periodic_geometry
    from island.epoxy.dynamics import last_frame

    from .recipe import write_json

    (mol,) = Chem.JSONToMols((root / "packing/molecule.json").read_text())
    site_map = json.loads((root / "packing/site-map.json").read_text())
    order = site_order(assignment["site_groups"], mol.GetNumAtoms())

    def audit(work, *, target=None):
        _, native, box, _, _ = last_frame(work / "final.dump")
        if native.shape != (len(order), 3):
            raise ValueError("Compression endpoint changed the atom inventory")
        xyz = np.empty_like(native)
        xyz[order] = native
        report = audit_periodic_geometry(
            mol,
            xyz,
            box,
            site_map=site_map,
            coordinate_mode="wrapped",
            expected_density=target,
            vdw_scale=packing.vdw_scale,
            max_reported_contacts=packing.max_reported_contacts,
        )
        result = json.loads((work / "result.json").read_text())
        if not math.isclose(
            report["density_g_cm3"], result["density_g_cm3"], rel_tol=1e-6
        ):
            report["status"] = "failed"
            report["reasons"].append("native_density_mismatch")
        write_json(work / "periodic-geometry.json", report)
        if report["status"] != "passed":
            raise ValueError(
                "MD endpoint geometry failed: " + ", ".join(report["reasons"])
            )

    return audit


def run(root, recipe, source, lammps, audit, *, pause=False):
    """Continue from NVT through the declared density targets in order."""
    from .recipe import checkpoint, digest, write_json
    from .recipe_md import run_segment

    cfg = recipe.compression
    outputs = []
    for index, target in enumerate(cfg.density_targets_g_cm3, 1):
        name = f"compression-{index:04d}"
        current = json.loads((source / "periodic-geometry.json").read_text())[
            "density_g_cm3"
        ]
        # Start from the audited box tree and bind each stage to its parent.
        if not 0 < current < target:
            raise ValueError("Compression target must exceed the source density")
        contract = {
            "target_density_g_cm3": target,
            "start_density_g_cm3": current,
            "parent_checkpoint_sha256": digest(source / "checkpoint.json"),
        }
        with checkpoint(root, name) as (work, exists):
            if not exists:
                write_json(work / "compression.json", contract)
                result = run_segment(
                    source,
                    work,
                    recipe.md,
                    cfg.steps_per_stage,
                    "nvt",
                    recipe.seed,
                    lammps,
                    restart=True,
                    box_scale=(current / target) ** (1 / 3),
                )
                result.update(stage=name, target_density_g_cm3=target)
                write_json(work / "result.json", result)
                audit(work, target=target)
            elif json.loads((work / "compression.json").read_text()) != contract:
                raise ValueError(
                    "Compression stage target or parent checkpoint changed"
                )
            outputs.append(json.loads((work / "result.json").read_text()))
        source = root / name
        fresh = not exists
        if (
            recipe.md.preparation is not None
            and recipe.md.preparation.compression_hold_steps
        ):
            from .recipe_preparation import hold

            hold_name = f"compression-hold-{index:04d}"
            fresh = fresh or not (root / hold_name / "checkpoint.json").exists()
            source, result = hold(
                root,
                recipe,
                source,
                lammps,
                audit,
                hold_name,
                recipe.md.preparation.compression_hold_steps,
            )
            outputs.append(result)
        if pause and fresh:
            break
    return source, outputs
