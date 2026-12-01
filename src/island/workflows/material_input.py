"""Schema-2 component inputs shared by finite chains and reaction networks.

Resolve lengths, sequences, end groups and stereochemistry before chemistry or
packing. The resulting explicit-H graphs are the reaction precursors.
"""

from copy import deepcopy
from hashlib import sha256

from rdkit import Chem


def capped_molecule(smiles):
    if not isinstance(smiles, str):
        raise ValueError("Molecule SMILES must be a string")
    mol = Chem.MolFromSmiles(smiles)
    if (
        mol is None
        or not mol.GetNumAtoms()
        or len(Chem.GetMolFrags(mol)) != 1
        or any(
            a.GetAtomicNum() == 0 or a.GetNumRadicalElectrons() for a in mol.GetAtoms()
        )
    ):
        raise ValueError("Molecules require one capped, closed-shell SMILES graph")
    return Chem.AddHs(mol)


def mass_statistics(masses):
    """Number/weight averages of the realized molecules, in g/mol."""
    if not masses:
        return None
    mn = sum(masses) / len(masses)
    mw = sum(m * m for m in masses) / sum(masses)
    return {
        "molecules": len(masses),
        "Mn_g_mol": mn,
        "Mw_g_mol": mw,
        "dispersity": mw / mn,
    }


def normalize_material(value):
    from island.epoxy.chemistry import AMINE, SILANE, THIOL
    from island.forcefields.assignment_core.topology import molecule, normalize

    from .recipe_chains import expand
    from .recipe_config import PolymerRecipe, positive

    raw = deepcopy(value)
    if type(raw.pop("schema", None)) is not int or value["schema"] != 2:
        raise ValueError("Material input requires schema 2")
    if set(raw) & {"architecture", "polymer", "cure", "chains", "material"}:
        raise ValueError(
            "Schema 2 uses components and optional reaction, without legacy architecture/cure/chains"
        )
    components = raw.pop("components")
    reaction = raw.pop("reaction", None)
    if not isinstance(components, list) or not components:
        raise ValueError("components must be a nonempty list")
    if reaction is not None and (
        not isinstance(reaction, dict) or "template" not in reaction
    ):
        raise ValueError("reaction requires an explicit template")
    template_name = reaction.get("template") if reaction is not None else None
    if template_name not in (None, "epoxy_amine", "epoxy_thiol", SILANE.name):
        raise ValueError("Unsupported reaction template")
    template = {"epoxy_thiol": THIOL, SILANE.name: SILANE}.get(template_name, AMINE)
    substrate_role = "vinyl" if template == SILANE else "epoxy"
    donor_role = "silane" if template == SILANE else "hardener"
    sites_key = "vinyls" if template == SILANE else "epoxides"
    translated, roles = [], {}
    for component in components:
        c = deepcopy(component)
        name = c.get("name")
        if not isinstance(name, str) or not name or name in roles:
            raise ValueError("Component names must be unique nonempty strings")
        role = c.pop("role", "inert" if reaction is None else None)
        if role not in (substrate_role, donor_role, "reactive", "inert"):
            raise ValueError(
                f"Reactive components require role {substrate_role}, {donor_role}, reactive or inert"
            )
        roles[name] = role
        if "chains" in c:
            raise ValueError("Schema 2 components use count, not chains")
        count = c.pop("count", len(c["lengths"]) if "lengths" in c else 1)
        positive(count, "component count", integer=True)
        c["chains"] = count
        if ("smiles" in c) == ("polymer" in c):
            raise ValueError("Each component requires exactly one of smiles or polymer")
        if "smiles" in c:
            if set(c) - {"name", "chains", "smiles"}:
                raise ValueError(
                    "Molecule components only accept name, count, role and smiles"
                )
            capped_molecule(c["smiles"])
            c.update(architecture="molecule", polymer={"smiles": c.pop("smiles")})
        elif "end_groups" not in c["polymer"]:
            raise ValueError(
                "Schema 2 polymers require explicit end_groups; use [null, null] to select H caps"
            )
        translated.append(c)
    # Reuse the same deterministic per-chain sequence and length draws as schema 1.
    finite = PolymerRecipe.from_dict(
        {**raw, "architecture": "mixture", "components": translated}
    )
    realized, all_masses, polymer_masses = [], [], []
    per_component = {name: [] for name in roles}
    for index, (name, cfg) in enumerate(expand(finite)):
        if cfg.architecture == "molecule":
            mol = capped_molecule(cfg.polymer["smiles"])
            metadata = {"architecture": "molecule", "dp": None, "sequence": []}
        else:
            graph = normalize(cfg.polymer_spec())
            if graph.blockers:
                raise ValueError(f"Unresolved precursor graph: {graph.blockers}")
            mol = molecule(graph)
            spec = cfg.polymer_spec()
            metadata = {
                "architecture": cfg.architecture,
                "dp": spec.degree_of_polymerization,
                "sequence": list(spec.sequence),
                "polymer": cfg.polymer,
            }
        rings = len(template.substrates(mol))
        donor_h = sum(map(len, template.donors(mol).values()))
        role = roles[name]
        if reaction is not None and (
            (role == substrate_role and (not rings or donor_h))
            or (role == donor_role and (rings or not donor_h))
            or (role == "inert" and (rings or donor_h))
            or (role == "reactive" and (not rings or not donor_h))
        ):
            raise ValueError(
                f"Component {name}: role disagrees with supported functional groups; use reactive for ambifunctional precursors"
            )
        serialized = Chem.MolsToJSON([mol])
        mass = sum(a.GetMass() for a in mol.GetAtoms())
        all_masses.append(mass)
        per_component[name].append(mass)
        if cfg.architecture != "molecule":
            polymer_masses.append(mass)
        realized.append(
            {
                "name": name,
                "role": role,
                "count": 1,
                "seed": cfg.seed,
                "molecule_json": serialized,
                "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True),
                "graph_sha256": sha256(serialized.encode()).hexdigest(),
                "atoms": mol.GetNumAtoms(),
                "mass_g_mol": mass,
                sites_key: rings,
                "donor_hydrogens": donor_h,
                "metadata": metadata,
            }
        )
    epi = sum(r[sites_key] for r in realized)
    donor = sum(r["donor_hydrogens"] for r in realized)
    report = {
        "schema": 2,
        "input_components": components,
        "reaction": reaction,
        "realized": realized,
        "all_molecules": mass_statistics(all_masses),
        "polymer_chains": mass_statistics(polymer_masses),
        "by_component": {n: mass_statistics(m) for n, m in per_component.items()},
        "functional_groups": {
            sites_key: epi,
            "donor_hydrogens": donor,
            (
                "donor_to_vinyl_ratio"
                if template == SILANE
                else "donor_to_epoxide_ratio"
            ): donor / epi if epi else None,
            "stoichiometric_conversion_ceiling": min(1, donor / epi) if epi else None,
        },
    }
    result = {**raw, "material": report}
    if reaction is None:
        result.update(architecture="mixture", components=translated)
        return result
    if not epi or not donor:
        raise ValueError(
            f"Reaction requires both {substrate_role} and {donor_role} components"
        )
    if template == SILANE and finite.forcefield.name != "pcff":
        raise ValueError("Hydrosilylation requires the pcff-vinyl-siloxane-v1 field")
    options = dict(reaction)
    options.pop("template")
    reserved = {
        "dgeba",
        "pacm",
        "petmp",
        "silane",
        "components",
        "seed",
        "packing_density",
        "epoxy_smiles",
        "hardener_smiles",
        "reaction_template",
    }
    if reserved & options.keys():
        raise ValueError(
            "Reaction counts and chemistry come from components; seed/density belong at recipe level"
        )
    # Reference-library PCFF/OPLS stays available through the same public schema.
    # Custom hydrosilylation inputs compile native precursor/product witnesses.
    # Other custom reaction graphs still require the GAFF graph backend.
    if finite.forcefield.name not in ("gaff", "gaff2"):
        expected = {substrate_role: template.substrate, donor_role: template.hardener}
        counts = dict.fromkeys(expected, 0)
        for r in realized:
            canonical = (
                Chem.MolToSmiles(Chem.MolFromSmiles(expected.get(r["role"], "")))
                if r["role"] in expected
                else None
            )
            if r["smiles"] != canonical:
                if template == SILANE:
                    result.update(
                        architecture="crosslinked",
                        cure={
                            **options,
                            "components": realized,
                            "reaction_template": template_name,
                        },
                    )
                    return result
                raise ValueError(
                    "Custom reactive components require GAFF/GAFF2; PCFF/OPLS require their reference reaction library"
                )
            counts[r["role"]] += 1
        cure = {
            **options,
            "dgeba": counts[substrate_role],
            (
                "silane"
                if template == SILANE
                else ("petmp" if template_name == "epoxy_thiol" else "pacm")
            ): counts[donor_role],
            "reaction_template": template_name,
        }
    else:
        cure = {**options, "components": realized, "reaction_template": template_name}
    result.update(architecture="crosslinked", cure=cure)
    return result


def main():
    """Inspect actual composition/stoichiometry without running an MD backend."""
    import argparse
    import json
    from pathlib import Path

    from .recipe_config import PolymerRecipe

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recipe", type=Path)
    args = parser.parse_args()
    recipe = PolymerRecipe.from_dict(json.loads(args.recipe.read_text()))
    if recipe.material is None:
        parser.error("Composition inspection requires a schema-2 material recipe")
    print(json.dumps(recipe.material, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
