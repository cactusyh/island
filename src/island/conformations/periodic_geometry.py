"""Finite-molecule geometry in orthorhombic periodic cells.

Exclusions apply only to the same finite molecular image. Contacts with another
image of a bonded neighbour are still nonbonded contacts. All image translations
within the cutoff are counted, including cells smaller than twice the cutoff.
"""

import itertools
from collections import Counter, defaultdict

import numpy as np
from rdkit import Chem

from island.chemistry._graph_traversal import indexed_bonds
from island.conformations.graph_templates import exclusions
from island.exceptions import ForceFieldError
from island.forcefields._emc_graph_input import _check_stereo


def _unwrap(mol, xyz, box):
    offsets = {}
    for root in range(len(xyz)):
        if root in offsets:
            continue
        offsets[root] = np.zeros(3, dtype=np.int64)
        queue = [root]
        while queue:
            i = queue.pop()
            for atom in mol.GetAtomWithIdx(i).GetNeighbors():
                j = atom.GetIdx()
                delta = (xyz[j] - xyz[i]) / box
                if np.any(
                    np.isclose(np.abs(delta - np.rint(delta)), 0.5, atol=1e-10, rtol=0)
                ):
                    raise ValueError("Ambiguous half-box bond in wrapped coordinates")
                proposed = offsets[i] - np.rint(delta).astype(np.int64)
                if j not in offsets:
                    offsets[j] = proposed
                    queue.append(j)
                elif not np.array_equal(offsets[j], proposed):
                    raise ValueError(
                        "Wrapped graph has winding cycles; finite molecules required"
                    )
    return xyz + np.array([offsets[i] for i in range(len(xyz))]) * box


def _owners(mol, site_map):
    groups = Chem.GetMolFrags(mol)
    owner = np.empty(mol.GetNumAtoms(), dtype=int)
    for number, group in enumerate(groups, 1):
        owner[list(group)] = number
    if site_map is None:
        return owner, len(groups)
    if len(site_map) != len(owner):
        raise ValueError("Site map must cover every atom")
    labels = []
    for i, row in enumerate(site_map):
        if (
            type(row.get("site_id")) is not int
            or row["site_id"] != i + 1
            or type(row.get("chain")) is not int
            or row["chain"] < 1
        ):
            raise ValueError("Invalid site/chain identity in site map")
        labels.append(row["chain"])
    if len(set(labels)) != len(groups):
        raise ValueError("Chain identities must match connected components")
    for group in groups:
        if len({labels[i] for i in group}) != 1:
            raise ValueError("One connected molecule has multiple chain identities")
        if [site_map[i].get("chain_site_id") for i in group] != list(
            range(1, len(group) + 1)
        ):
            raise ValueError("Invalid chain-local atom mapping")
    return np.array(labels), len(groups)


def _translations(delta, box, cutoff):
    lower = np.ceil((-cutoff - delta) / box).astype(int)
    upper = np.floor((cutoff - delta) / box).astype(int)
    for shift in itertools.product(
        *(range(a, b + 1) for a, b in zip(lower, upper, strict=True))
    ):
        vector = delta + np.array(shift) * box
        squared = float(np.dot(vector, vector))
        if squared < cutoff * cutoff:
            yield np.array(shift, dtype=int), squared**0.5


def audit_periodic_geometry(
    mol,
    xyz,
    box,
    *,
    site_map=None,
    expected_density=None,
    vdw_scale=0.6,
    coordinate_mode="unwrapped",
    max_reported_contacts=100,
):
    """Return counts and bounded contact witnesses; never alter the input graph.

    PACKMOL coordinates are unwrapped finite-molecule coordinates. Wrapped input
    must explicitly select ``wrapped`` and have unambiguous minimum-image bonds.
    Site IDs are one-based RDKit atom indices; image_j translates atom j relative
    to the unwrapped finite molecules, not relative to individually wrapped atoms.
    """
    xyz, box = np.asarray(xyz, dtype=float), np.asarray(box, dtype=float)
    n = mol.GetNumAtoms()
    if not n or xyz.shape != (n, 3) or not np.isfinite(xyz).all():
        raise ValueError("Coordinates must be finite and cover every atom")
    if box.shape != (3,) or not np.isfinite(box).all() or np.any(box <= 0):
        raise ValueError("Positive orthorhombic box lengths required")
    if (
        type(vdw_scale) not in (int, float)
        or not np.isfinite(vdw_scale)
        or not 0 < vdw_scale <= 1
    ):
        raise ValueError("vdw_scale must be finite in (0, 1]")
    if type(max_reported_contacts) is not int or max_reported_contacts < 0:
        raise ValueError("max_reported_contacts must be a nonnegative integer")
    if coordinate_mode not in ("wrapped", "unwrapped"):
        raise ValueError("Unknown coordinate_mode")
    if any(
        not a.GetAtomicNum() or a.GetNumImplicitHs() or a.GetNumExplicitHs()
        for a in mol.GetAtoms()
    ):
        raise ValueError("Capped explicit-H graph required")
    if expected_density is not None and (
        type(expected_density) not in (int, float)
        or not np.isfinite(expected_density)
        or expected_density <= 0
    ):
        raise ValueError("Expected density must be positive and finite")
    owners, chains = _owners(mol, site_map)
    positions = _unwrap(mol, xyz, box) if coordinate_mode == "wrapped" else xyz.copy()
    table = Chem.GetPeriodicTable()
    radii = np.array([table.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])
    cutoff = 2 * float(max(radii)) * vdw_scale
    # Bound image enumeration for pathological microscopic cells, without
    # returning a partial count as a successful audit.
    if np.any(~np.isfinite(radii)) or np.any(radii <= 0) or np.any(box < cutoff / 3):
        raise ValueError(
            "Unsupported radii or cell too small for bounded image enumeration"
        )
    wrapped = positions % box
    if np.max(np.abs(positions / box)) > 1e12:
        raise ValueError("Coordinate image indices exceed reliable precision")
    image_indices = np.rint((positions - wrapped) / box).astype(np.int64)
    density = sum(a.GetMass() for a in mol.GetAtoms()) / (0.602214076 * np.prod(box))
    reasons = []
    if expected_density is not None and not np.isclose(
        density, expected_density, rtol=1e-8, atol=0
    ):
        reasons.append("density_mismatch")
    bad_bonds, ratios, periodic_ratios = [], [], []
    for bond in indexed_bonds(mol):
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        reference = table.GetRcovalent(
            mol.GetAtomWithIdx(i).GetAtomicNum()
        ) + table.GetRcovalent(mol.GetAtomWithIdx(j).GetAtomicNum())
        delta = positions[j] - positions[i]
        ratio = float(np.linalg.norm(delta) / reference)
        periodic_ratio = float(
            np.linalg.norm(delta - np.rint(delta / box) * box) / reference
        )
        ratios.append(ratio)
        periodic_ratios.append(periodic_ratio)
        if not 0.55 < ratio < 1.6 or not 0.55 < periodic_ratio < 1.6:
            bad_bonds.append(
                {
                    "sites": [i + 1, j + 1],
                    "ratio": ratio,
                    "periodic_ratio": periodic_ratio,
                }
            )
    if bad_bonds:
        reasons.append("bond_geometry")
    try:
        _check_stereo(mol, positions)
    except ForceFieldError as exc:
        reasons.append("stereochemistry:" + str(exc))
    excluded = exclusions(mol)
    bins = np.maximum(1, np.floor(box / cutoff).astype(np.int64))
    width = box / bins
    keys = np.minimum(np.floor(wrapped / width).astype(np.int64), bins - 1)
    cells = defaultdict(list)
    for i, key in enumerate(keys):
        cells[tuple(key)].append(i)
    counts = Counter({"intramolecular": 0, "self_image": 0, "intermolecular": 0})
    contacts, checks = [], 0
    neighbor_cells = {
        cell: sorted(
            {
                tuple((np.array(cell) + delta) % bins)
                for delta in itertools.product((-1, 0, 1), repeat=3)
            }
        )
        for cell in cells
    }
    single_image = bool(np.all(box > 2 * cutoff))
    for i, key in enumerate(keys):
        candidates = np.array(
            [
                j
                for cell in neighbor_cells[tuple(key)]
                for j in cells.get(cell, ())
                if j >= i
            ],
            dtype=int,
        )
        checks += len(candidates)
        if single_image:
            # At most one periodic translation per pair can be inside cutoff.
            # Vectorize the broad pair search; retain exact per-pair witnesses.
            deltas = wrapped[candidates] - wrapped[i]
            shifts = -np.rint(deltas / box).astype(np.int64)
            vectors = deltas + shifts * box
            squared = np.einsum("ij,ij->i", vectors, vectors)
            thresholds = vdw_scale * (radii[i] + radii[candidates])
            selected = np.flatnonzero(squared < thresholds * thresholds)
            near = (
                (
                    int(candidates[k]),
                    shifts[k],
                    float(squared[k] ** 0.5),
                    float(thresholds[k]),
                )
                for k in selected
            )
        else:
            near = (
                (int(j), shift, distance, float(vdw_scale * (radii[i] + radii[j])))
                for j in candidates
                for shift, distance in _translations(
                    wrapped[j] - wrapped[i], box, vdw_scale * (radii[i] + radii[j])
                )
            )
        for j, shift, distance, threshold in near:
            translation = shift - (image_indices[j] - image_indices[i])
            same_image = not np.any(translation)
            if i == j and tuple(translation) <= (0, 0, 0):
                continue
            if owners[i] == owners[j] and same_image and j in excluded[i]:
                continue
            kind = (
                "intermolecular"
                if owners[i] != owners[j]
                else "intramolecular"
                if same_image
                else "self_image"
            )
            counts[kind] += 1
            if len(contacts) < max_reported_contacts:
                contacts.append(
                    {
                        "sites": [i + 1, j + 1],
                        "image_j": translation.tolist(),
                        "kind": kind,
                        "distance_A": distance,
                        "threshold_A": threshold,
                    }
                )
    reasons.extend(k for k, v in counts.items() if v)
    return {
        "schema": "island.periodic_geometry.v1",
        "status": "failed" if reasons else "passed",
        "reasons": reasons,
        "atoms": n,
        "chains": chains,
        "box_A": box.tolist(),
        "density_g_cm3": float(density),
        "expected_density_g_cm3": expected_density,
        "coordinate_mode": coordinate_mode,
        "vdw_scale": vdw_scale,
        "site_map_checked": site_map is not None,
        "contact_counts": dict(counts),
        "contacts": contacts,
        "contacts_truncated": sum(counts.values()) > len(contacts),
        "candidate_pairs": checks,
        "invalid_bond_count": len(bad_bonds),
        "invalid_bonds": bad_bonds[:max_reported_contacts],
        "bond_length_ratio_range": [min(ratios), max(ratios)] if ratios else None,
        "periodic_bond_length_ratio_range": [min(periodic_ratios), max(periodic_ratios)]
        if ratios
        else None,
        "exclusions": "1-2/1-3 only within the same finite molecular image",
        "ring_threading": "unmeasured",
        "physical_validation": "unmeasured",
    }
