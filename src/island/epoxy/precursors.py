"""Explicit-H precursor graph validation, deterministic embedding and provenance."""

from hashlib import sha256

from rdkit import Chem

from .chemistry import SILANE


def graphs(components, template):
    if not isinstance(components, list) or not components:
        raise ValueError("Reaction components must be a nonempty list")
    result = []
    substrate_role, donor_role, sites_key = (
        ("vinyl", "silane", "vinyls")
        if template == SILANE
        else ("epoxy", "hardener", "epoxides")
    )
    for row in components:
        raw = row["molecule_json"]
        if sha256(raw.encode()).hexdigest() != row["graph_sha256"]:
            raise ValueError("Precursor graph checksum mismatch")
        parsed = Chem.JSONToMols(raw)
        if len(parsed) != 1:
            raise ValueError("One graph required per precursor")
        mol = Chem.Mol(parsed[0])
        Chem.SanitizeMol(mol)
        if (
            len(Chem.GetMolFrags(mol)) != 1
            or row["count"] != 1
            or type(row["count"]) is not int
            or type(row["seed"]) is not int
            or not 0 < row["seed"] <= 900_000_000
            or any(
                a.GetAtomicNum() == 0 or a.GetNumRadicalElectrons() or a.GetTotalNumHs()
                for a in mol.GetAtoms()
            )
        ):
            raise ValueError(
                "Precursors must be capped, explicit-H connected graphs with valid counts/seeds"
            )
        epi = len(template.substrates(mol))
        donor = sum(map(len, template.donors(mol).values()))
        if (
            epi != row[sites_key]
            or donor != row["donor_hydrogens"]
            or mol.GetNumAtoms() != row["atoms"]
        ):
            raise ValueError("Precursor functional-group/atom counts changed")
        if row["role"] not in (substrate_role, donor_role, "reactive", "inert") or (
            row["role"] == substrate_role
            and (not epi or donor)
            or row["role"] == donor_role
            and (epi or not donor)
            or row["role"] == "inert"
            and (epi or donor)
            or row["role"] == "reactive"
            and (not epi or not donor)
        ):
            raise ValueError("Precursor role disagrees with functional groups")
        result.append(mol)
    if not sum(len(template.substrates(m)) for m in result) or not sum(
        sum(map(len, template.donors(m).values())) for m in result
    ):
        raise ValueError("Reaction requires substrate sites and donor hydrogens")
    return result


def mixture(components, template):
    parts = graphs(components, template)
    combined = None
    for i, (mol, row) in enumerate(zip(parts, components, strict=True)):
        mol.RemoveAllConformers()
        # The same graph adapter used by finite chains validates stereochemistry.
        from island.forcefields._emc_graph_input import graph_input

        source = graph_input(mol, row["seed"])
        mol = source.mol
        conf = Chem.Conformer(mol.GetNumAtoms())
        for j, xyz in enumerate(source.xyz):
            conf.SetAtomPosition(j, xyz)
        mol.RemoveAllConformers()
        mol.AddConformer(conf)
        for atom in mol.GetAtoms():
            atom.SetIntProp("monomer", i)
        parts[i] = mol
        combined = (
            Chem.Mol(mol) if combined is None else Chem.CombineMols(combined, mol)
        )
    Chem.SanitizeMol(combined)
    return parts, combined


def site_map(components):
    rows = []
    for precursor, c in enumerate(components, 1):
        offset = len(rows)
        rows.extend(
            {
                "site_id": offset + j + 1,
                "precursor": precursor,
                "component": c["name"],
                "role": c["role"],
                "precursor_site_id": j + 1,
            }
            for j in range(c["atoms"])
        )
    return rows


def reference_site_map(cfg, components):
    """Map reference-library atom order back to schema-2 precursor identities."""
    available = set(range(len(components)))
    rows = []
    for smiles, count in (
        (cfg.epoxy_smiles, cfg.dgeba),
        (cfg.hardener_smiles, cfg.hardener_count),
    ):
        query = Chem.AddHs(Chem.MolFromSmiles(smiles))
        for _ in range(count):
            for index in sorted(available):
                source = Chem.JSONToMols(components[index]["molecule_json"])[0]
                mapping = source.GetSubstructMatch(query, useChirality=True)
                if len(mapping) == source.GetNumAtoms() == query.GetNumAtoms():
                    break
            else:
                raise ValueError("Reference graph does not map to material components")
            available.remove(index)
            row = components[index]
            offset = len(rows)
            rows.extend(
                {
                    "site_id": offset + j + 1,
                    "precursor": index + 1,
                    "component": row["name"],
                    "role": row["role"],
                    "precursor_site_id": source_index + 1,
                }
                for j, source_index in enumerate(mapping)
            )
    if available:
        raise ValueError("Unused material component in reference cure")
    return rows
