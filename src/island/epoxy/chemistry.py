"""Mapped epoxy ring opening and vinyl siloxane addition with stable RDKit site IDs."""

from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import AllChem

DGEBA = "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"
PACM = "NC1CCC(CC1)CC1CCC(N)CC1"
PETMP = "C(COC(=O)CCS)(COC(=O)CCS)(COC(=O)CCS)COC(=O)CCS"
EPOXIDE = Chem.MolFromSmarts("[CH2;r3]1[CH;r3][O;r3]1")


def monomer(smiles, seed):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=seed) != 0:
        raise ValueError("Monomer embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    return mol


def epoxides(mol):
    Chem.GetSymmSSSR(mol)
    return {c: o for c, _, o in mol.GetSubstructMatches(EPOXIDE)}


def donor_sites(mol, atomic_number):
    sites = {}
    for a in mol.GetAtoms():
        if (
            a.GetAtomicNum() == atomic_number
            and not a.GetFormalCharge()
            and not a.GetIsAromatic()
            and (
                atomic_number != 7 or a.GetHybridization() == Chem.HybridizationType.SP3
            )
            and (atomic_number != 16 or a.GetTotalValence() == 2)
        ):
            sites[a.GetIdx()] = tuple(
                sorted(h.GetIdx() for h in a.GetNeighbors() if h.GetAtomicNum() == 1)
            )
    return sites


def amines(mol):
    return donor_sites(mol, 7)


@dataclass(frozen=True)
class Addition:
    carbon: int
    oxygen: int
    nitrogen: int
    hydrogen: int

    @property
    def donor(self):
        return self.nitrogen


@dataclass(frozen=True)
class ThiolAddition:
    carbon: int
    oxygen: int
    sulfur: int
    hydrogen: int

    @property
    def donor(self):
        return self.sulfur


@dataclass(frozen=True)
class RingOpening:
    name: str
    hardener: str
    element: int
    sites_per_hardener: int
    max_additions: int
    event_type: type
    reference_names: tuple[str, ...]
    product_donor_angle_deg: float | None = None

    substrate = DGEBA
    substrates = staticmethod(epoxides)
    remaining_key = "remaining_epoxides"
    conversion_key = "epoxy_conversion"
    hydrogen_distance = 0.97

    @staticmethod
    def partner(event):
        return event.oxygen

    def ring_path(self, edit, c, partner, donor):
        edit.RemoveBond(c, partner)
        path = Chem.GetShortestPath(edit, c, donor)
        edit.AddBond(c, partner, Chem.BondType.SINGLE)
        return path

    def donors(self, mol):
        return donor_sites(mol, self.element)

    def apply(self, edit, event):
        """Commit the mapped ring opening and donor-H transfer to a writable graph."""
        edit.RemoveBond(event.carbon, event.oxygen)
        edit.RemoveBond(event.donor, event.hydrogen)
        edit.AddBond(event.carbon, event.donor, Chem.BondType.SINGLE)
        edit.AddBond(event.oxygen, event.hydrogen, Chem.BondType.SINGLE)

    def event(self, record):
        return self.event_type(
            **{k: record[k] for k in self.event_type.__dataclass_fields__}
        )


AMINE = RingOpening(
    "pacm", PACM, 7, 2, 2, Addition, ("dgeba", "pacm", "secondary", "tertiary")
)
# Equilibrium angle of the native PCFF c,sc,c thioether angle (degrees).
THIOL = RingOpening(
    "petmp", PETMP, 16, 4, 1, ThiolAddition, ("dgeba", "petmp", "thioether"), 97.5
)


@dataclass(frozen=True)
class SilylationEvent:
    carbon: int  # terminal CH2; receives the new Si-C bond
    substituted_carbon: int  # receives the transferred hydrogen
    donor: int
    hydrogen: int


class Hydrosilylation(RingOpening):
    """Anti-Markovnikov addition of siloxane Si-H to terminal vinyl groups."""

    substrate = "C=C[Si](C)(C)O[Si](C)(C)O[Si](C)(C)C=C"
    remaining_key = "remaining_vinyls"
    conversion_key = "vinyl_conversion"
    hydrogen_distance = 1.09
    explicit_vinyl = Chem.MolFromSmarts("[CH2]=[CH]-[SiX4](-[CH3])(-[CH3])-[OX2]-[Si]")
    hydride = Chem.MolFromSmarts("[SiX4](-[CH3])(-[CH3])(-[OX2]-[Si])-[#1]")

    def donors(self, mol):
        return {si: (h,) for si, *_, h in mol.GetSubstructMatches(self.hydride)}

    def substrates(self, mol):
        return {c: v for c, v, *_ in mol.GetSubstructMatches(self.explicit_vinyl)}

    @staticmethod
    def partner(event):
        return event.substituted_carbon

    def ring_path(self, edit, c, partner, donor):
        return Chem.GetShortestPath(edit, c, donor)

    def apply(self, edit, event):
        c, v, si, h = event.carbon, self.partner(event), event.donor, event.hydrogen
        edit.GetBondBetweenAtoms(c, v).SetBondType(Chem.BondType.SINGLE)
        edit.RemoveBond(si, h)
        edit.AddBond(si, c, Chem.BondType.SINGLE)
        edit.AddBond(v, h, Chem.BondType.SINGLE)


SILANE = Hydrosilylation(
    "hydrosilylation",
    "C[Si](CCC[Si](C)(C)O[SiH](C)C)(CCC[Si](C)(C)O[SiH](C)C)CCC[Si](C)(C)O[SiH](C)C",
    14,
    3,
    1,
    SilylationEvent,
    ("divinyl", "trihydride", "beta_adduct"),
)
TEMPLATES = {t.name: t for t in (AMINE, THIOL, SILANE)}


def react(mol, events, template=AMINE):
    rings, donors = template.substrates(mol), template.donors(mol)
    edit = Chem.RWMol(mol)
    used = set()
    for e in events:
        if not isinstance(e, template.event_type):
            raise ValueError("Ineligible reaction event type")
        partner = template.partner(e)
        touched = {e.carbon, partner, e.donor, e.hydrogen}
        if (
            len(touched) != 4
            or used & touched
            or rings.get(e.carbon) != partner
            or e.hydrogen not in donors.get(e.donor, ())
            or mol.GetBondBetweenAtoms(e.carbon, e.donor) is not None
        ):
            raise ValueError("Ineligible or overlapping reaction event")
        used.update(touched)
        template.apply(edit, e)
    product = edit.GetMol()
    Chem.SanitizeMol(product)
    return product


def reference_reactions(seed=2026, template=AMINE):
    d, p = monomer(template.substrate, seed), monomer(template.hardener, seed)
    sites = template.donors(p)
    if len(sites) != template.sites_per_hardener or any(
        len(h) != template.max_additions for h in sites.values()
    ):
        raise ValueError(
            "Reference hardener functionality disagrees with reaction template"
        )
    n = min(sites)
    c, o = next(iter(template.substrates(d).items()))
    product = p
    reactions = []
    for h in sites[n]:
        offset = product.GetNumAtoms()
        pre = Chem.CombineMols(product, d)
        event = template.event_type(offset + c, offset + o, n, h)
        product = react(pre, [event], template)
        reactions.append((pre, event, product))
    return d, p, reactions


def reference_models(seed, template):
    d, p, rx = reference_reactions(seed, template)
    return list(
        zip(template.reference_names, [d, p, *(post for _, _, post in rx)], strict=True)
    )
