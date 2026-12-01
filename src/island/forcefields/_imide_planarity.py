"""Complete imide graph assignments with OPLS Fourier planarity terms."""

import re

from island.exceptions import ForceFieldError

MARKER = "# ISLAND opls-imide-research-v1 requires final-graph imide impropers"


def requires_imide_graph(field, directory):
    if field != "opls/2024/opls-aa":
        return False
    with (directory / (field + ".prm")).open() as handle:
        handle.readline()
        return handle.readline().rstrip() == MARKER


def _carbon_ring(mol, *atoms):
    return any(
        len(r) == 6
        and all(atom.GetIdx() in r for atom in atoms)
        and all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6
            and mol.GetAtomWithIdx(i).GetIsAromatic()
            for i in r
        )
        for r in mol.GetRingInfo().AtomRings()
    )


def _validate_domain(mol, n, carbonyls, acyls, sub, model):
    # Check the final graph independently of EMC's ring-label matching.
    ring = {a.GetIdx() for a in (n, *carbonyls, *acyls)}
    if model[0] == "d":
        ok = not n.IsInRing() and all(not c.IsInRing() for c in carbonyls)
    else:
        ok = any(set(r) == ring and len(r) == 5 for r in mol.GetRingInfo().AtomRings())
    if model[0] == "p":
        ok &= _carbon_ring(mol, *acyls)
    else:
        ok &= all(
            a.GetDegree() == 4
            and all(b.GetAtomicNum() in (1, 6) for b in a.GetNeighbors())
            for a in acyls
        )
    if model[1] == "a":
        ok &= _carbon_ring(mol, sub)
    elif model[1] == "m":
        ok &= (
            sub.GetAtomicNum() == 6
            and sub.GetDegree() == 4
            and all(
                a.GetIdx() == n.GetIdx() or a.GetAtomicNum() in (1, 6)
                for a in sub.GetNeighbors()
            )
        )
    else:
        ok &= sub.GetAtomicNum() == 1
    if not ok or any(
        a.GetFormalCharge() or a.GetNumRadicalElectrons()
        for a in (n, *carbonyls, *acyls, sub)
    ):
        raise ForceFieldError(
            "Outside the J126 neutral imide scaffold/substituent domain"
        )


def imide_terms(mol, rows, mapped):
    """Return one ordered improper per trigonal N and per imide carbonyl C."""
    from rdkit import Chem

    from .opls_imide import INCREMENTS

    ids = {indices[0]: k for k, indices in mapped.items()}

    def kind(a):
        return rows[ids[a.GetIdx()]][-1]

    records = []
    assigned_carbonyls = set()
    for n in mol.GetAtoms():
        if n.GetAtomicNum() != 7:
            continue
        carbonyls, acyls, oxygens, others = [], [], [], []
        for a in n.GetNeighbors():
            oxygen = [
                b
                for b in a.GetNeighbors()
                if b.GetAtomicNum() == 8
                and mol.GetBondBetweenAtoms(a.GetIdx(), b.GetIdx()).GetBondType()
                == Chem.BondType.DOUBLE
            ]
            if a.GetAtomicNum() == 6 and len(oxygen) == 1:
                carbonyls.append(a)
                oxygens += oxygen
                acyls.extend(b for b in a.GetNeighbors() if b.GetAtomicNum() == 6)
            else:
                others.append(a)
        model = kind(n)[2:] if kind(n).startswith("ni") else None
        if model not in INCREMENTS:
            if len(carbonyls) == 2 and any(a.GetAtomicNum() == 6 for a in others):
                raise ForceFieldError(
                    "N-substituted imide lacks a qualified J126 nitrogen type"
                )
            continue
        if (len(carbonyls), len(others), len(acyls)) != (2, 1, 2) or any(
            kind(c) != "ci" + model for c in carbonyls
        ):
            raise ForceFieldError("Imide typing disagrees with carbonyl connectivity")
        sub = others[0]
        _validate_domain(mol, n, carbonyls, acyls, sub, model)
        alpha_type = "c3a" if model[0] == "p" else "c4"
        sub_type = {"m": "c4", "a": "c3a", "h": "h1n"}[model[1]]
        if (
            any(
                kind(o) != "o1=" or o.GetDegree() != 1 or o.GetFormalCharge()
                for o in oxygens
            )
            or any(kind(a) != alpha_type for a in acyls)
            or kind(sub) != sub_type
        ):
            raise ForceFieldError(
                "Imide bond-charge increments require qualified neighboring types"
            )
        assigned_carbonyls.update(c.GetIdx() for c in carbonyls)
        # Axis N-sub makes interchange of equivalent carbonyls symmetric.
        records.append((1, carbonyls[0], n, sub, carbonyls[1]))
        for c, o, a in zip(carbonyls, oxygens, acyls, strict=True):
            records.append((2, o, c, n, a))
    carbon_types = {"ci" + model for model in INCREMENTS}
    if assigned_carbonyls != {
        a.GetIdx() for a in mol.GetAtoms() if kind(a) in carbon_types
    }:
        raise ForceFieldError("Imide carbonyl lacks a qualified imide nitrogen")
    return [(t, *(ids[a.GetIdx()] for a in atoms)) for t, *atoms in records]


def add_impropers(mol, rows, mapped, data, params):
    terms = imide_terms(mol, rows, mapped)
    if not terms:
        return data, params
    if re.search(r"(?mi)^\s*\d+\s+impropers\s*$", data) or re.search(
        r"(?m)^improper_style", params
    ):
        raise ForceFieldError(
            "Mixed native/imide improper styles require explicit qualification"
        )
    for name, count in [("dihedrals", len(terms)), ("dihedral types", 2)]:
        replacement = "impropers" if name == "dihedrals" else "improper types"
        data, n = re.subn(
            rf"(?m)^( *\d+ +{name})$", rf"\1\n{count} {replacement}", data
        )
        if n != 1:
            raise ForceFieldError("Unexpected native topology counts")
    data += (
        "\nImpropers\n\n"
        + "".join(f"{i} {' '.join(map(str, t))}\n" for i, t in enumerate(terms, 1))
        + "\n"
    )
    # BOSS 161 and 160. E=(V2/2)*(1-cos(2*phi)), kcal/mol.
    params += "\nimproper_style cvff\nimproper_coeff 1 1.0 -1 2 # imide N\nimproper_coeff 2 10.5 -1 2 # imide C=O\n"
    return data, params


def localize_fused_imides(mol):
    """Write the lactam resonance form for aromatic five-ring imides in EMC.

    The caller owns this fragment copy. Keep aromatic bonds on the fused
    carbocycle, explicit C=O bonds, substituent bonds, stereo and site order.
    """
    from rdkit import Chem

    rings = mol.GetRingInfo().AtomRings()
    aromatic_sixes = [
        set(r)
        for r in rings
        if len(r) == 6
        and all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6
            and mol.GetAtomWithIdx(i).GetIsAromatic()
            for i in r
        )
    ]
    for ring in rings:
        if len(ring) != 5:
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        nitrogens = [
            a
            for a in atoms
            if a.GetAtomicNum() == 7 and a.GetIsAromatic() and a.GetFormalCharge() == 0
        ]
        if len(nitrogens) != 1:
            continue
        n = nitrogens[0]
        carbonyls = [
            a
            for a in n.GetNeighbors()
            if a.GetIdx() in ring
            and a.GetAtomicNum() == 6
            and any(
                b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetOtherAtom(a).GetAtomicNum() == 8
                for b in a.GetBonds()
            )
        ]
        fused = set(ring) - {n.GetIdx(), *(a.GetIdx() for a in carbonyls)}
        if len(carbonyls) != 2 or not any(fused <= r for r in aromatic_sixes):
            continue
        for a in [n, *carbonyls]:
            a.SetIsAromatic(False)
            for bond in a.GetBonds():
                if bond.GetOtherAtomIdx(a.GetIdx()) in ring:
                    bond.SetIsAromatic(False)
                    bond.SetBondType(Chem.BondType.SINGLE)
    mol.UpdatePropertyCache(strict=True)
