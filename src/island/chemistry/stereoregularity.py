"""Declarative absolute-CIP sequences for mixed, multi-center repeat units.

The words isotactic/syndiotactic here describe a declared CIP reference pattern,
not an inference of meso/racemo dyads across different repeat chemistries.
"""

import math
import random
from dataclasses import dataclass
from hashlib import sha256


@dataclass(frozen=True)
class StereoRegularity:
    mode: str
    references: tuple[tuple[str, int, str], ...] = ()
    axis: str = "chain"
    coupling: str = "repeat"
    inverted_fraction: float = 0.5
    seed: int = 2026

    def __post_init__(self):
        object.__setattr__(self, "references", tuple(tuple(r) for r in self.references))
        if self.mode not in ("isotactic", "syndiotactic", "atactic"):
            raise ValueError("Unknown stereoregularity mode")
        if self.axis not in ("chain", "repeat_type"):
            raise ValueError("stereoregularity axis must be chain or repeat_type")
        if self.coupling not in ("repeat", "independent"):
            raise ValueError("stereoregularity coupling must be repeat or independent")
        if type(self.seed) is not int or self.seed < 0:
            raise ValueError("stereoregularity seed must be a nonnegative integer")
        if (
            type(self.inverted_fraction) not in (int, float)
            or not math.isfinite(self.inverted_fraction)
            or not 0 <= self.inverted_fraction <= 1
        ):
            raise ValueError("inverted_fraction must be finite in [0, 1]")
        for r in self.references:
            if (
                len(r) != 3
                or not isinstance(r[0], str)
                or not r[0]
                or type(r[1]) is not int
                or r[1] < 0
                or r[2] not in ("R", "S")
            ):
                raise ValueError(
                    "References require repeat label, source atom index and R/S"
                )
        if len({r[:2] for r in self.references}) != len(self.references):
            raise ValueError("Duplicate stereoregularity reference site")


def assignments(library, sequence, policy):
    """Return explicit (repeat index, source atom index, absolute CIP) targets."""
    from island.chemistry.stereochemistry import inspect_repeat_unit_stereochemistry
    from island.exceptions import UnsupportedStereochemistryError

    if not isinstance(policy, StereoRegularity):
        raise ValueError("stereoregularity requires StereoRegularity settings")
    used = set(sequence)
    centers = {label: [] for label in used}
    if policy.references:
        for label, index, state in policy.references:
            if label not in used:
                raise ValueError("Stereoregularity reference names an unused repeat")
            mol = library[label].mol
            if (
                index >= mol.GetNumAtoms()
                or not mol.GetAtomWithIdx(index).GetAtomicNum()
            ):
                raise ValueError(
                    "Stereoregularity reference must be a retained repeat atom"
                )
            centers[label].append((index, state))
    else:
        for label in sorted(used):
            for center in inspect_repeat_unit_stereochemistry(
                library[label]
            ).relevant_centers:
                if not center.assigned:
                    raise UnsupportedStereochemistryError(
                        "Unassigned backbone center: encode @/@@ or provide stereoregularity references"
                    )
                centers[label].append((center.atom_index, center.cip_label))
    if not any(centers.values()):
        raise UnsupportedStereochemistryError(
            "Stereoregularity has no controlled centers"
        )
    # Channels bind random streams to chemistry identifiers rather than library
    # insertion order. Coupled centers in a repeat share one inversion decision.
    rows, channels, occurrences = [], {}, {label: 0 for label in used}
    for repeat, label in enumerate(sequence):
        phase = repeat if policy.axis == "chain" else occurrences[label]
        occurrences[label] += 1
        for index, reference in sorted(centers[label]):
            channel = (
                (label, index)
                if policy.coupling == "independent"
                else ((label,) if policy.axis == "repeat_type" else ())
            )
            channels.setdefault(channel, {})[repeat] = False
            rows.append((repeat, index, reference, phase, channel))
    if policy.mode == "atactic":
        for channel, values in channels.items():
            count = math.floor(len(values) * policy.inverted_fraction + 0.5)
            bits = [True] * count + [False] * (len(values) - count)
            salt = int.from_bytes(sha256(repr(channel).encode()).digest()[:8], "big")
            random.Random(policy.seed + salt).shuffle(bits)
            channels[channel] = dict(zip(values, bits, strict=True))
    result = []
    for repeat, index, reference, phase, channel in rows:
        inverted = (
            phase % 2 == 1
            if policy.mode == "syndiotactic"
            else channels[channel][repeat]
            if policy.mode == "atactic"
            else False
        )
        state = {"R": "S", "S": "R"}[reference] if inverted else reference
        result.append((repeat, index, state))
    return tuple(result)
