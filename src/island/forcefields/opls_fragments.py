"""Conservative full-graph OPLS assignment through overlapping capped fragments.

Only native EMC increment-charge profiles are eligible. Molecular QM charges
need a separately demonstrated fragment-size convergence protocol.
"""

import json
from collections import defaultdict, deque
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from rdkit import Chem

from island.epoxy.parameters import data_text
from island.forcefields._emc_graph_input import chemical_input, graph_input
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_graph import _section

SECTIONS = {
    "Bonds": "bond",
    "Angles": "angle",
    "Dihedrals": "dihedral",
    "Impropers": "improper",
}


@dataclass(frozen=True)
class FragmentPlan:
    molecule_json: str
    mapping: tuple
    core_sites: tuple
    cut_bonds: tuple
    safe_sites: tuple


def _distances(mol, seeds, limit=None):
    distances = {s: 0 for s in seeds}
    queue = deque(seeds)
    while queue:
        i = queue.popleft()
        if limit is not None and distances[i] >= limit:
            continue
        for a in mol.GetAtomWithIdx(i).GetNeighbors():
            j = a.GetIdx()
            if j not in distances:
                distances[j] = distances[i] + 1
                queue.append(j)
    return distances


def _safe_cut(bond):
    return (
        bond.GetBondType() == Chem.BondType.SINGLE
        and not bond.IsInRing()
        and all(
            a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3
            for a in (bond.GetBeginAtom(), bond.GetEndAtom())
        )
    )


def fragment_plan(graph, *, radius=11, guard=9):
    """Preserve complete rings and cut only saturated non-ring C-C bonds.

    Caps get mapping None. Transferable sites are at least guard bonds from
    every changed boundary atom. Every original atom has a protected core.
    """
    if (
        type(radius) is not int
        or type(guard) is not int
        or guard < 9
        or radius < guard + 2
    ):
        raise ValueError("Require integer radius >= guard+2 and guard >= 9")
    mol, sites, _ = chemical_input(graph)
    if any(a.GetNumImplicitHs() or a.GetNumExplicitHs() for a in mol.GetAtoms()):
        raise ValueError("Fragment plans require explicit hydrogens")
    groups = {}
    for center in range(mol.GetNumAtoms()):
        distance = _distances(mol, [center], radius)
        keep = {i for i, d in distance.items() if d <= radius}
        queue = deque(keep)
        while queue:
            i = queue.popleft()
            for bond in mol.GetAtomWithIdx(i).GetBonds():
                j = bond.GetOtherAtomIdx(i)
                if j not in keep and not _safe_cut(bond):
                    keep.add(j)
                    queue.append(j)
        groups.setdefault(tuple(sorted(keep)), []).append(center)
    result = []
    for selected, centers in groups.items():
        keep = set(selected)
        cuts = [
            (a, neighbor.GetIdx())
            for a in sorted(keep)
            for neighbor in mol.GetAtomWithIdx(a).GetNeighbors()
            if neighbor.GetIdx() not in keep
        ]
        distances = _distances(mol, [a for a, b in cuts], guard - 1) if cuts else {}
        safe = {i for i in keep if not cuts or distances.get(i, 10**9) >= guard}
        if not set(centers) <= safe:
            raise ValueError("Fragment context is insufficient for a requested core")
        edited = Chem.RWMol(mol)
        for a, b in cuts:
            atom = edited.GetAtomWithIdx(a)
            atom.SetNumExplicitHs(atom.GetNumExplicitHs() + 1)
        for i in reversed(range(mol.GetNumAtoms())):
            if i not in keep:
                edited.RemoveAtom(i)
        frag = edited.GetMol()
        frag.RemoveAllConformers()
        Chem.SanitizeMol(frag)
        frag = Chem.AddHs(frag)
        mapping = tuple(sites[i] for i in selected) + (None,) * (
            frag.GetNumAtoms() - len(selected)
        )
        result.append(
            FragmentPlan(
                Chem.MolsToJSON([frag]),
                mapping,
                tuple(sites[i] for i in centers),
                tuple((sites[a], sites[b]) for a, b in cuts),
                tuple(sites[i] for i in sorted(safe)),
            )
        )
    return result


def _records(assignment, plan):
    """Bind every coefficient to native fields; type IDs alone are never portable."""
    tables = {k: defaultdict(list) for k in ("atom", *SECTIONS.values())}
    pairs = {}
    styles = []
    for line in assignment.parameters.splitlines():
        command, _, label = line.partition("#")
        r = command.split()
        if not r:
            continue
        if r[0] == "mass":
            tables["atom"][int(r[1])].append((r[2:], label.strip()))
        elif r[0] == "pair_coeff":
            if r[1] != r[2]:
                raise ValueError(
                    "Explicit cross-pair overrides require a dedicated fragment model"
                )
            pairs[int(r[1])] = r[3:]
        elif r[0].endswith("_coeff"):
            kind = r[0][:-6]
            if kind not in tables:
                raise ValueError("Unsupported cross-term field")
            tables[kind][int(r[1])].append((r[2:], label.strip()))
        elif (
            r[0].endswith("_style")
            or r[0] in ("pair_modify", "special_bonds")
            or (r[0] == "variable" and r[1] in ("cutoff", "charge_cutoff"))
        ):
            styles.append(" ".join(r))
    mapped = {i: plan.mapping[ss[0]] for i, ss in assignment.site_groups.items()}
    atomrows = {
        int(r[0]): r
        for r in (
            line.split() for line in _section(assignment.data, "Atoms").splitlines()
        )
    }
    atoms = {}
    for native, site in mapped.items():
        if site not in plan.safe_sites:
            continue
        row = atomrows[native]
        t = int(row[2])
        if not tables["atom"].get(t) or t not in pairs:
            raise ValueError("Missing native nonbonded term")
        atoms[site] = (
            json.dumps([tables["atom"][t], pairs[t]], sort_keys=True),
            float(row[3]),
        )
    owned = {s: [] for s in plan.safe_sites}
    for section, kind in SECTIONS.items():
        for line in _section(assignment.data, section).splitlines():
            r = line.split("#", 1)[0].split()
            typ = int(r[1])
            ss = tuple(mapped[int(v)] for v in r[2:])
            anchors = (
                ss if kind == "bond" else ss[1:3] if kind == "dihedral" else ss[1:2]
            )
            for site in anchors:
                if site not in owned:
                    continue
                if None in ss:
                    raise ValueError(
                        "Artificial cap leaked into transferable interactions"
                    )
                if not tables[kind].get(typ):
                    raise ValueError("Missing native " + kind + " coefficients")
                if kind != "improper":
                    ss = min(ss, ss[::-1])
                owned[site].append(
                    (section, json.dumps(tables[kind][typ], sort_keys=True), ss)
                )
    return styles, atoms, owned


@dataclass(frozen=True)
class FragmentAssignment:
    field: str
    field_sha256: dict
    data: str
    parameters: str
    site_groups: dict
    added_hydrogen_ids: tuple
    coordinate_source: str
    provenance: dict
    model: dict | None = None

    @property
    def site_to_atom_id(self):
        return {s: i for i, ss in self.site_groups.items() for s in ss}


def assign_fragmented_opls(
    graph, directory, *, field_dir, radius=11, guard=9, seed=2026, backend_timeout=30
):
    field = Path(field_dir).resolve()
    manifest = json.loads((field / "profile.json").read_text())
    if manifest.get("profile") not in (
        "opls-polymer-v6",
        "opls-polymer-v7",
        "opls-polymer-v8",
    ):
        raise ValueError(
            "Fragment transfer is qualified only for explicit native increment-charge v6-v8 profiles"
        )
    for name, digest in manifest["installed"].items():
        if sha256((field / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Fragment field differs from its manifest")
    # Reconstruct the pinned profile; a caller-written manifest is insufficient.
    from tempfile import TemporaryDirectory

    from island.forcefields.emc_profiles import install

    with TemporaryDirectory() as temporary:
        expected = install(manifest["profile"], Path(temporary) / "field")["installed"]
    if expected != manifest["installed"]:
        raise ValueError("Unqualified fragment parameter profile")
    source = graph_input(graph, seed)
    # Keep stable IDs for generated H when the original graph had implicit H.
    plans = fragment_plan(source.mol, radius=radius, guard=guard)
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=False)
    observations = {}
    styles = None
    receipts = []
    native_cache = {}
    for n, plan in enumerate(plans):
        mol = Chem.JSONToMols(plan.molecule_json)[0]
        key = Chem.MolToSmiles(mol, canonical=True)
        order = json.loads(mol.GetProp("_smilesAtomOutputOrder"))
        mol = Chem.RenumberAtoms(mol, order)
        plan = replace(
            plan,
            molecule_json=Chem.MolsToJSON([mol]),
            mapping=tuple(plan.mapping[i] for i in order),
        )
        cached = key in native_cache
        if not cached:
            native_cache[key] = assign_polymer_parameters(
                mol, "opls", field_dir=field, seed=seed, backend_timeout=backend_timeout
            )
        native = native_cache[key]
        if native.field_sha256 != manifest["installed"]:
            raise ValueError("Parameter source changed during fragment assignment")
        current, atoms, owned = _records(native, plan)
        if styles is not None and styles != current:
            raise ValueError("Conflicting native force-field conventions")
        styles = current
        for site, atom in atoms.items():
            observation = (atom, tuple(sorted(owned[site])))
            if site in observations and observations[site] != observation:
                raise ValueError(
                    "Conflicting overlapping fragment parameters at site "
                    + str(source.sites[site])
                )
            observations[site] = observation
        receipt = {
            "plan": asdict(plan),
            "source_site_mapping": [
                None if i is None else source.sites[i] for i in plan.mapping
            ],
            "assignment": asdict(native),
            "cache_reused": cached,
        }
        path = out / f"fragment-{n:04d}.json"
        path.write_text(json.dumps(receipt, indent=2) + "\n")
        receipts.append(
            {
                "path": path.name,
                "sha256": sha256(path.read_bytes()).hexdigest(),
                "atoms": mol.GetNumAtoms(),
                "protected_cores": list(plan.core_sites),
            }
        )
    if set(observations) != set(range(source.mol.GetNumAtoms())):
        raise ValueError("Incomplete final-graph atom coverage")
    coefficient_tables = {k: {} for k in ("atom", *SECTIONS.values())}
    atoms = []
    terms = {s: [] for s in SECTIONS}
    seen = {s: {} for s in SECTIONS}

    def register(kind, key):
        return coefficient_tables[kind].setdefault(
            key, len(coefficient_tables[kind]) + 1
        )

    for site in range(source.mol.GetNumAtoms()):
        atom, local = observations[site]
        atoms.append((register("atom", atom[0]), atom[1]))
        for sec, key, ss in local:
            if ss in seen[sec] and seen[sec][ss] != key:
                raise ValueError("Conflicting interaction coefficients")
            seen[sec][ss] = key
    neighbors = {
        a.GetIdx(): {b.GetIdx() for b in a.GetNeighbors()}
        for a in source.mol.GetAtoms()
    }
    canon = lambda x: min(tuple(x), tuple(x)[::-1])
    expected = {
        "Bonds": {canon((a, b)) for a in neighbors for b in neighbors[a]},
        "Angles": {
            canon((a, b, c))
            for b in neighbors
            for a, c in combinations(neighbors[b], 2)
        },
        "Dihedrals": {
            canon((a, b, c, d))
            for b in neighbors
            for c in neighbors[b]
            for a, d in product(neighbors[b] - {c}, neighbors[c] - {b})
            if a != d
        },
    }
    for sec, required in expected.items():
        if set(seen[sec]) != required:
            raise ValueError("Incomplete final-graph " + sec)
    for part in Chem.GetMolFrags(source.mol):
        if (
            abs(
                sum(atoms[i][1] for i in part)
                - sum(source.mol.GetAtomWithIdx(i).GetFormalCharge() for i in part)
            )
            > 1e-6
        ):
            raise ValueError(
                "Fragment component charge is not conserved; no correction performed"
            )
    for sec, values in terms.items():
        for ss, key in sorted(seen[sec].items()):
            values.append((register(SECTIONS[sec], key), list(ss)))
    commands = list(styles)
    for kind, table in coefficient_tables.items():
        for key, typ in table.items():
            if kind == "atom":
                mass, pair = json.loads(key)
                for values, label in mass:
                    commands.append(f"mass {typ} {' '.join(values)} # {label}")
                commands.append(f"pair_coeff {typ} {typ} {' '.join(pair)}")
            else:
                for values, label in json.loads(key):
                    commands.append(f"{kind}_coeff {typ} {' '.join(values)} # {label}")
    box = source.bounds[:, 1] - source.bounds[:, 0]
    xyz = source.xyz - source.bounds[:, 0]
    membership = [0] * len(atoms)
    for number, part in enumerate(Chem.GetMolFrags(source.mol), 1):
        for i in part:
            membership[i] = number
    data = data_text(
        atoms,
        terms,
        {k: len(t) for k, t in coefficient_tables.items()},
        xyz,
        box,
        membership,
    ).replace("ISLAND periodic epoxy network", "ISLAND OPLS fragment transfer")
    # Structural diagnostics read masses from data; LAMMPS also accepts the
    # identical mass commands retained in the native parameter include.
    mass_rows = []
    for key, typ in coefficient_tables["atom"].items():
        mass, _pair = json.loads(key)
        if len(mass) != 1 or len(mass[0][0]) != 1:
            raise ValueError("Ambiguous native mass declaration")
        mass_rows.append(f"{typ} {mass[0][0][0]} # {mass[0][1]}")
    data = data.replace(
        "\nAtoms\n\n", "\nMasses\n\n" + "\n".join(mass_rows) + "\n\nAtoms\n\n"
    )
    result = FragmentAssignment(
        "opls/2024/opls-aa",
        manifest["installed"],
        data,
        "\n".join(commands) + "\n",
        {i + 1: (s,) for i, s in enumerate(source.sites)},
        source.generated,
        source.coordinate_source,
        {
            "profile": manifest["profile"],
            "radius": radius,
            "guard": guard,
            "fragments": receipts,
            "native_backend_calls": len(native_cache),
            "guard_rationale": "native typing depth 6 + term endpoint distance 2 + boundary buffer 1",
            "input_graph_sha256": sha256(
                Chem.MolsToJSON([source.mol]).encode()
            ).hexdigest(),
            "charge_method": "native increments",
            "charge_correction": False,
            "physical_validation": False,
        },
    )
    (out / "assignment.json").write_text(json.dumps(asdict(result), indent=2) + "\n")
    return result
