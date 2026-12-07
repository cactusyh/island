"""Explicit bounded packing and independent periodic-geometry acceptance."""

import math
from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class RecipePacking:
    max_attempts: int = 4
    packmol_timeout_seconds: float | None = 600
    vdw_scale: float = 0.6
    max_reported_contacts: int = 100
    packmol_disable_movebad: bool = False
    strategy: str = "direct"
    batch_chains: int = 15
    loops_per_batch: int = 100
    boundary_margin_A: float = 0.2
    max_rollbacks: int = 2
    rollback_batches: int = 1

    def __post_init__(self):
        if self.strategy not in ("direct", "staged"):
            raise ValueError("packing strategy must be direct or staged")
        for name, low in (
            ("batch_chains", 1),
            ("loops_per_batch", 1),
            ("max_rollbacks", 0),
            ("rollback_batches", 1),
        ):
            if type(getattr(self, name)) is not int or getattr(self, name) < low:
                raise ValueError(f"{name} must be an integer >= {low}")
        if (
            type(self.boundary_margin_A) not in (int, float)
            or not math.isfinite(self.boundary_margin_A)
            or self.boundary_margin_A < 0
        ):
            raise ValueError("boundary_margin_A must be finite and nonnegative")
        if self.strategy == "direct" and (
            self.batch_chains != 15
            or self.loops_per_batch != 100
            or self.boundary_margin_A != 0.2
            or self.max_rollbacks != 2
            or self.rollback_batches != 1
        ):
            raise ValueError("Batch settings require staged packing")
        if type(self.packmol_disable_movebad) is not bool:
            raise ValueError("packmol_disable_movebad must be a boolean")
        if type(self.max_attempts) is not int or not 1 <= self.max_attempts <= 100:
            raise ValueError("max_attempts must be an integer in [1, 100]")
        if self.packmol_timeout_seconds is not None and (
            type(self.packmol_timeout_seconds) not in (float, int)
            or not math.isfinite(self.packmol_timeout_seconds)
            or self.packmol_timeout_seconds <= 0
        ):
            raise ValueError(
                "packmol_timeout_seconds must be null or positive and finite"
            )
        if (
            type(self.vdw_scale) not in (float, int)
            or not math.isfinite(self.vdw_scale)
            or not 0 < self.vdw_scale <= 1
        ):
            raise ValueError("vdw_scale must be finite in (0, 1]")
        if (
            type(self.max_reported_contacts) is not int
            or self.max_reported_contacts < 0
        ):
            raise ValueError("max_reported_contacts must be a nonnegative integer")

    def payload(self):
        value = asdict(self)
        if self.strategy == "direct":
            for name in (
                "strategy",
                "batch_chains",
                "loops_per_batch",
                "boundary_margin_A",
                "max_rollbacks",
                "rollback_batches",
            ):
                value.pop(name)
        return value


class PackingGeometryError(RuntimeError):
    """PACKMOL returned coordinates that fail independent periodic checks."""


def assemble(chains, recipes):
    """Bind finite chain membership to the exact RDKit atom ordering."""
    from rdkit import Chem

    mol = Chem.Mol(chains[0])
    site_map = []
    for number, (chain, (component, _)) in enumerate(
        zip(chains, recipes, strict=True), 1
    ):
        if number > 1:
            mol = Chem.CombineMols(mol, chain)
        offset = len(site_map)
        site_map.extend(
            {
                "site_id": offset + j,
                "chain": number,
                "component": component,
                "chain_site_id": j,
            }
            for j in range(1, chain.GetNumAtoms() + 1)
        )
    mol.RemoveAllConformers()
    return mol, site_map


def verify_rigid_placement(chains, xyz):
    """Check that coordinate rows retain each atoms' identity under a proper rotation."""
    import numpy as np

    if (
        xyz.shape != (sum(chain.GetNumAtoms() for chain in chains), 3)
        or not np.isfinite(xyz).all()
    ):
        raise ValueError("PACKMOL coordinates do not match the atom inventory")
    offset, worst = 0, 0.0
    for chain in chains:
        reference = chain.GetConformer().GetPositions()
        placed = xyz[offset : offset + len(reference)]
        offset += len(reference)
        reference = reference - reference.mean(axis=0)
        placed = placed - placed.mean(axis=0)
        u, _, vt = np.linalg.svd(reference.T @ placed)
        if np.linalg.det(u @ vt) < 0:
            u[:, -1] *= -1
        residual = float(np.linalg.norm(reference @ u @ vt - placed, axis=1).max())
        worst = max(worst, residual)
    return worst
