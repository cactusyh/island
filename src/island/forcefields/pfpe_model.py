"""Public model metadata without altering the pinned PFPE source implementation."""

from dataclasses import dataclass

from island.forcefields.pfpe import PFPEAssignment


@dataclass(frozen=True)
class PFPEModelAssignment(PFPEAssignment):
    model: dict | None = None
