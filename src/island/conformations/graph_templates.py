"""Bounded local-fragment growth on a fixed explicit-H molecular graph.

Single non-ring bridges define a tree of rigid fragments. Aromatic rings,
multiple bonds and amide bonds stay inside fragments. Geometry preparation is
independent of the subsequently selected simulation force field.
"""

import itertools
import json
import math
import time
from collections import defaultdict, deque
from dataclasses import asdict, dataclass
from hashlib import sha256

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from island.conformations.local_templates import _rotation_between
from island.conformations.local_validation import transfer_fragment_chirality
from island.conformations.random_walk import _axis_rotation
from island.exceptions import ConformationGenerationError


@dataclass(frozen=True)
class GraphTemplateSettings:
    attempts_per_fragment: int = 80
    max_rollbacks: int = 2000
    rollback_fragments: int = 1
    max_rollback_fragments: int = 16
    max_fragment_atoms: int = 160
    vdw_scale: float = 0.6
    local_relaxation: str = "none"
    relaxation_steps: int = 100

    def __post_init__(self):
        for key in (
            "attempts_per_fragment",
            "rollback_fragments",
            "max_rollback_fragments",
            "max_fragment_atoms",
            "relaxation_steps",
        ):
            if type(getattr(self, key)) is not int or getattr(self, key) < 1:
                raise ValueError(key + " must be a positive integer")
        if type(self.max_rollbacks) is not int or self.max_rollbacks < 0:
            raise ValueError("max_rollbacks must be a nonnegative integer")
        if (
            type(self.vdw_scale) not in (float, int)
            or not math.isfinite(self.vdw_scale)
            or not 0 < self.vdw_scale <= 1
        ):
            raise ValueError("vdw_scale must be finite in (0, 1]")
        if self.local_relaxation not in ("none", "uff"):
            raise ValueError("local_relaxation must be none or uff")


class NeighborGrid:
    """Mutable cell list; no full pair-distance matrix or scan of placed atoms."""

    def __init__(self, radii, scale):
        self.radii = np.asarray(radii)
        self.scale = scale
        self.width = 2 * max(radii) * scale
        self.cells = defaultdict(dict)
        self.locations = {}
        self.distance_checks = 0

    def key(self, xyz):
        return tuple(np.floor(xyz / self.width).astype(int))

    def add(self, indices, xyz):
        for i, point in zip(indices, xyz, strict=True):
            key = self.key(point)
            self.cells[key][i] = point.copy()
            self.locations[i] = key

    def remove(self, indices):
        for i in indices:
            key = self.locations.pop(i)
            del self.cells[key][i]
            if not self.cells[key]:
                del self.cells[key]

    def clashes(self, indices, xyz, excluded):
        for i, point in zip(indices, xyz, strict=True):
            cell = self.key(point)
            for delta in itertools.product((-1, 0, 1), repeat=3):
                key = tuple(a + b for a, b in zip(cell, delta, strict=True))
                for j, other in self.cells.get(key, {}).items():
                    if j in excluded[i]:
                        continue
                    self.distance_checks += 1
                    threshold = self.scale * (self.radii[i] + self.radii[j])
                    diff = point - other
                    if np.dot(diff, diff) < threshold * threshold:
                        return True
        return False


def exclusions(mol):
    adjacency = [{a.GetIdx() for a in atom.GetNeighbors()} for atom in mol.GetAtoms()]
    return [
        {i} | neighbors | {k for j in neighbors for k in adjacency[j]}
        for i, neighbors in enumerate(adjacency)
    ]


def partition(mol):
    """Return fragments and their directed attachment ports in source atom order."""
    # Reuse the sanitized source's ring cache. Rebuilding even a nonsymmetric
    # cache forces downstream RDKit operations to symmetrize it again.
    try:
        mol.GetRingInfo().NumRings()
    except RuntimeError:
        Chem.GetSymmSSSR(mol)
    amide = Chem.MolFromSmarts("[C,S,P](=[O,S,N])-[N,O,S]")
    protected = {
        tuple(sorted((a, c)))
        for a, _, c in mol.GetSubstructMatches(amide, maxMatches=0)
    }
    heavy_degree = [
        sum(n.GetAtomicNum() > 1 for n in a.GetNeighbors()) for a in mol.GetAtoms()
    ]
    cuts = []
    parent = list(range(mol.GetNumAtoms()))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if (
            b.GetBondType() == Chem.BondType.SINGLE
            and not b.IsInRing()
            and heavy_degree[i] > 1
            and heavy_degree[j] > 1
            and tuple(sorted((i, j))) not in protected
        ):
            cuts.append((i, j))
        else:
            parent[find(j)] = find(i)
    groups = defaultdict(list)
    for i in range(mol.GetNumAtoms()):
        groups[find(i)].append(i)
    fragments = sorted(groups.values(), key=lambda ids: ids[0])
    owner = {a: k for k, ids in enumerate(fragments) for a in ids}
    edges = defaultdict(list)
    for i, j in cuts:
        left, right = owner[i], owner[j]
        edges[left].append((right, i, j))
        edges[right].append((left, j, i))
    # Preorder keeps every parent before its children, including after rollback.
    order, seen, stack = [], set(), [(0, None, None)]
    while stack:
        k, previous, connection = stack.pop()
        if k in seen:
            raise ValueError("Fragment quotient is not a tree")
        seen.add(k)
        order.append((k, previous, connection))
        stack.extend(
            (other, k, (outer, inner))
            for other, outer, inner in sorted(edges[k], reverse=True)
            if other != previous
        )
    if len(seen) != len(fragments):
        raise ValueError("Graph-template growth requires one connected molecule")
    # Grow short side arms before continuing a long backbone. Otherwise a comb
    # finishes its entire backbone before attempting the first graft, whose
    # parent can then lie far outside the bounded rollback window.
    subtree = {k: len(ids) for k, ids in enumerate(fragments)}
    for k, previous, _ in reversed(order):
        if previous is not None:
            subtree[previous] += subtree[k]
    # Advance all active arms together so a star's next arm does not start
    # hundreds of accepted fragments after its parent. A prefix of this order
    # still contains every parent, so suffix rollback remains valid.
    order, queue = [], deque([(0, None, None)])
    while queue:
        k, previous, connection = queue.popleft()
        order.append((k, previous, connection))
        children = [edge for edge in edges[k] if edge[0] != previous]
        queue.extend(
            (other, k, (outer, inner))
            for other, outer, inner in sorted(
                children, key=lambda edge: (subtree[edge[0]], edge[0])
            )
        )
    return fragments, edges, order


def template(source, ids, ports, seed, settings, cache):
    edit = Chem.RWMol()
    mapping = {}
    for i in ids:
        atom = Chem.Atom(source.GetAtomWithIdx(i))
        atom.SetAtomMapNum(0)
        mapping[i] = edit.AddAtom(atom)
    for i in ids:
        for bond in source.GetAtomWithIdx(i).GetBonds():
            j = bond.GetOtherAtomIdx(i)
            if j in mapping and i < j:
                edit.AddBond(mapping[i], mapping[j], bond.GetBondType())
                edit.GetBondBetweenAtoms(mapping[i], mapping[j]).SetIsAromatic(
                    bond.GetIsAromatic()
                )
    caps, directions = {}, {}
    for number, (_, inside, outside) in enumerate(sorted(ports)):
        atom = Chem.Atom(6)
        atom.SetIsotope(800 + number)
        cap = edit.AddAtom(atom)
        edit.AddBond(mapping[inside], cap, Chem.BondType.SINGLE)
        caps[cap] = outside
        directions[(inside, outside)] = (mapping[inside], cap)
    fragment = edit.GetMol()
    transfer_fragment_chirality(
        source,
        fragment,
        {v: k for k, v in mapping.items()},
        caps,
        {v: k for k, v in mapping.items()},
        0,
    )
    Chem.SanitizeMol(fragment)
    Chem.AssignStereochemistry(fragment, cleanIt=True, force=True)
    fragment = Chem.AddHs(fragment)
    if fragment.GetNumAtoms() > settings.max_fragment_atoms:
        raise ValueError(
            f"Rigid fragment has {fragment.GetNumAtoms()} atoms, exceeds max_fragment_atoms={settings.max_fragment_atoms}"
        )
    # JSON retains indexed connectivity and stereo. No source atom IDs or coordinates.
    indexed = {
        "atoms": [
            (
                a.GetAtomicNum(),
                a.GetIsotope(),
                a.GetFormalCharge(),
                str(a.GetChiralTag()),
                a.GetNumRadicalElectrons(),
                a.GetNumExplicitHs(),
                a.GetNoImplicit(),
            )
            for a in fragment.GetAtoms()
        ],
        "bonds": [
            (
                b.GetBeginAtomIdx(),
                b.GetEndAtomIdx(),
                str(b.GetBondType()),
                str(b.GetStereo()),
                list(b.GetStereoAtoms()),
            )
            for b in fragment.GetBonds()
        ],
    }
    key = sha256(json.dumps(indexed, sort_keys=True).encode()).hexdigest()
    if key not in cache:
        params = AllChem.ETKDGv3()
        params.randomSeed = (seed + int(key[:8], 16)) % 2147483647
        params.maxIterations = 1000
        if AllChem.EmbedMolecule(fragment, params) != 0:
            raise ConformationGenerationError(
                "Local graph fragment ETKDG failed: " + key
            )
        relaxation = None
        if settings.local_relaxation == "uff":
            if not AllChem.UFFHasAllMoleculeParams(fragment):
                raise ValueError("Requested local UFF relaxation lacks parameters")
            relaxation = AllChem.UFFOptimizeMolecule(
                fragment, maxIters=settings.relaxation_steps
            )
        cache[key] = (fragment.GetConformer().GetPositions().copy(), relaxation)
    xyz, relaxed = cache[key]
    vectors = {}
    for edge, (i, j) in directions.items():
        vector = xyz[j] - xyz[i]
        vectors[edge] = vector / np.linalg.norm(vector)
    return (
        xyz[: len(ids)].copy(),
        vectors,
        {
            "template_sha256": key,
            "embedded_atoms": fragment.GetNumAtoms(),
            "uff_status": relaxed,
        },
    )


def validate_geometry(mol, xyz, scale):
    """Check coordinates independently of growth, preserving atom-indexed stereo."""
    from island.forcefields._emc_graph_input import _check_stereo

    if xyz.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid final coordinate array")
    _check_stereo(mol, xyz)
    table = Chem.GetPeriodicTable()
    ratios = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        reference = table.GetRcovalent(
            mol.GetAtomWithIdx(i).GetAtomicNum()
        ) + table.GetRcovalent(mol.GetAtomWithIdx(j).GetAtomicNum())
        ratio = float(np.linalg.norm(xyz[i] - xyz[j]) / reference)
        if not 0.55 < ratio < 1.6:
            raise ValueError(f"Invalid bond geometry at atoms {i}, {j}: ratio={ratio}")
        ratios.append(ratio)
    radii = [table.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()]
    grid = NeighborGrid(radii, scale)
    excluded = exclusions(mol)
    for i, point in enumerate(xyz):
        if grid.clashes([i], [point], excluded):
            raise ValueError(f"Final geometry has nonbonded overlap at atom {i}")
        grid.add([i], [point])
    return {
        "finite_coordinates": True,
        "specified_stereo_checked_from_3d": True,
        "bond_length_ratio_range": [min(ratios), max(ratios)] if ratios else None,
        "nonbonded_exclusions": "1-2 and 1-3",
        "vdw_scale": scale,
        "clashes": 0,
        "ring_threading": "unmeasured",
    }


def grow_graph(mol, *, seed=2026, settings=None):
    """Generate coordinates on an owned copy; never edit chemistry or assign an FF."""
    if type(seed) is not int or not 0 <= seed < 2147483647:
        raise ValueError("seed must be an integer in [0, 2147483647)")
    settings = settings or GraphTemplateSettings()
    source = Chem.Mol(mol)
    source.RemoveAllConformers()
    if not source.GetNumAtoms() or any(
        not a.GetAtomicNum() or a.GetNumImplicitHs() or a.GetNumExplicitHs()
        for a in source.GetAtoms()
    ):
        raise ValueError("Graph-template growth requires a capped explicit-H graph")
    start = time.monotonic()
    fragments, edges, order = partition(source)
    cache, pieces, frames, records = {}, {}, {}, {}
    for k, ids in enumerate(fragments):
        pieces[k], frames[k], records[k] = template(
            source, ids, edges[k], seed, settings, cache
        )
    table = Chem.GetPeriodicTable()
    radii = [table.GetRvdw(a.GetAtomicNum()) for a in source.GetAtoms()]
    if any(not math.isfinite(r) or r <= 0 for r in radii):
        raise ValueError("Missing elemental geometric radius")
    grid = NeighborGrid(radii, settings.vdw_scale)
    excluded = exclusions(source)
    positions = np.zeros((source.GetNumAtoms(), 3))
    local_index = {a: j for ids in fragments for j, a in enumerate(ids)}
    first = order[0][0]
    positions[fragments[first]] = pieces[first] - pieces[first].mean(axis=0)
    rotations = {first: np.eye(3)}
    grid.add(fragments[first], positions[fragments[first]])
    rng = np.random.default_rng(seed)
    index, trials, rejected, rollbacks = 1, 0, 0, 0
    blocked_counts = defaultdict(int)
    while index < len(order):
        k, previous, (outer, inner) = order[index]
        direction = rotations[previous] @ frames[previous][(outer, inner)]
        alignment = _rotation_between(frames[k][(inner, outer)], -direction)
        length = table.GetRcovalent(
            source.GetAtomWithIdx(outer).GetAtomicNum()
        ) + table.GetRcovalent(source.GetAtomWithIdx(inner).GetAtomicNum())
        target = positions[outer] + length * direction
        local = pieces[k] - pieces[k][local_index[inner]]
        for _ in range(settings.attempts_per_fragment):
            trials += 1
            rotation = _axis_rotation(direction, rng.uniform(-np.pi, np.pi)) @ alignment
            candidate = local @ rotation.T + target
            if grid.clashes(fragments[k], candidate, excluded):
                rejected += 1
                continue
            # Check the next attachment atoms before accepting this torsion.
            # Their positions are fixed by this fragment; twisting the next
            # fragment cannot repair an attachment already inside an old atom.
            blocked = False
            for other, anchor, future in edges[k]:
                if other == previous:
                    continue
                future_length = table.GetRcovalent(
                    source.GetAtomWithIdx(anchor).GetAtomicNum()
                ) + table.GetRcovalent(source.GetAtomWithIdx(future).GetAtomicNum())
                point = candidate[local_index[anchor]] + future_length * (
                    rotation @ frames[k][(anchor, future)]
                )
                if grid.clashes([future], [point], excluded):
                    blocked = True
                    break
            if blocked:
                rejected += 1
                continue
            positions[fragments[k]] = candidate
            grid.add(fragments[k], candidate)
            rotations[k] = rotation
            blocked_counts[index] = 0
            index += 1
            break
        else:
            if rollbacks >= settings.max_rollbacks:
                raise ConformationGenerationError(
                    f"Graph growth exhausted at fragment {index}/{len(order)} after {trials} trials",
                    attempts=trials,
                    rejected_trials=rejected,
                    rollback_count=rollbacks,
                )
            rollbacks += 1
            blocked_counts[index] += 1
            depth = min(
                settings.max_rollback_fragments,
                settings.rollback_fragments + blocked_counts[index] // 3,
            )
            rewind = max(1, index - depth)
            for removed, _, _ in order[rewind:index]:
                grid.remove(fragments[removed])
                del rotations[removed]
            index = rewind
    validation = validate_geometry(source, positions, settings.vdw_scale)
    conf = Chem.Conformer(source.GetNumAtoms())
    for i, point in enumerate(positions):
        conf.SetAtomPosition(i, point)
    source.AddConformer(conf)
    metadata = {
        "method": "graph_templates",
        "traversal": "breadth_first_short_subtree_first",
        "seed": seed,
        "settings": asdict(settings),
        "fragments": len(fragments),
        "unique_templates": len(cache),
        "maximum_embedded_atoms": max(r["embedded_atoms"] for r in records.values()),
        "trials": trials,
        "rejected": rejected,
        "rollbacks": rollbacks,
        "distance_checks": grid.distance_checks,
        "seconds": time.monotonic() - start,
        "validation": validation,
        "geometry_forcefield": "UFF (local capped fragments only)"
        if settings.local_relaxation == "uff"
        else None,
        "simulation_forcefield_assigned": False,
        "connection_lengths": "RDKit covalent radius sums",
        "sampling": "initial geometry; uniform bridge torsions; not equilibrium",
        "templates": list(records.values()),
    }
    return source, metadata
