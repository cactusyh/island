"""Scoped reconstruction of the native acyclic N,N-dialkyl carbamate model.

The native definition explicitly assigns n3am0 to carbamates, but its generated
increment table omits that C-N pair (only primary/secondary residues exist).
The added zero increment is derived from the source class charges, not copied
from an explicit tertiary-carbamate residue. This remains an opt-in research
reconstruction with unchanged native bonded terms, not a new physical fit.
"""

from hashlib import sha256
from itertools import combinations_with_replacement

from .opls_polymer_v4 import SOURCE_SHA256

PARENT = "opls-source-domains-v1"
PROFILE = "opls-tertiary-carbamate-research-v1"
KIND = "n3tc"


def validate_source(directory):
    raw = directory / "opls/2024/src/oplsaa.par"
    if sha256(raw.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("BOSS source differs from pinned identity")
    text = (directory / "opls/2024/opls-aa.define").read_text()
    if "n3am0\tN\t-\t-\t0\tN(C(=O)(O))(~C)(C)" not in text:
        raise ValueError("Native tertiary-carbamate typing declaration missing")


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1 or "(?" not in text or "(n3tc)" in text:
        raise ValueError("Unexpected OPLS typing table")
    text = text.replace("(?", "(?\n  (n3tc)", 1)
    carbon = "C(~*)(~*)(~*)"
    # Acyclic CH3, CH2R, CHR2 N substituents; no directly attached O/F/aryl.
    alkyl = ["C" + f"({carbon})" * n + "(H)" * (3 - n) for n in range(3)]
    oxygen_alkyl = ["C" + f"({carbon})" * n + "(H)" * (3 - n) for n in range(4)]
    rows = []
    for first, second in combinations_with_replacement(alkyl, 2):
        for other in oxygen_alkyl:
            pattern = f"N(C(=O)(O({other})))({first})({second})"
            rows.append(f"{18500 + len(rows)}\t{KIND}\tN\t-\t-\t0\t{pattern}\n")
    return text.replace(marker, "".join(rows) + marker)


def parameters(text):
    if "\nn3tc\t" in text:
        raise ValueError("Tertiary-carbamate extension already present")
    # Source N=-0.14, each adjacent alpha carbon gains +0.07 (row 617).
    # The two native C-N increments already supply N=-0.14, so the remaining
    # carbonyl C-N increment must be exactly zero to recover those charges.
    for required in (
        "c4\tn3am0\t0.07\t-0.07",
        "c3oe\tn3am1\t0\t0",
        "c3oe\to1=\t0.43\t-0.43",
        "c3oe\to2s\t0.08\t-0.08",
        "n3am0\tn3am0\t3.25\t0.17",
    ):
        if required not in text:
            raise ValueError("Native carbamate charge prerequisites changed")
    rows = {
        "MASS": "n3tc 14.0067 N 3 0 239 Scoped tertiary carbamate N\n",
        "EQUIVALENCE": "n3tc n3tc n3am0 n3am0 n3am0 n3am0 n3am0\n",
        "INCREMENT": "c4 n3tc 0.07 -0.07\nc3oe n3tc 0 0\n",
        "NONBOND": "n3tc n3tc 3.25 0.17\n",
    }
    for section, value in rows.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError("Unexpected OPLS parameter table")
        text = text.replace(
            marker,
            "".join("\t".join(line.split()) + "\n" for line in value.splitlines())
            + marker,
        )
    return text


EDITS = {"top": typing, "prm": parameters}
EVIDENCE = {
    "boss_source_sha256": SOURCE_SHA256,
    "model_status": "research_source_class_reconstruction_not_bulk_qualified",
    "source": "Pinned BOSS 239/243/245/246; native n3am0 carbamate declaration; ETCA/MECA carbonyl/alkoxy charges; native carbamate proper terms 302/303/304",
    "derived_increment": "c3oe/n3tc = 0/0, required by N=-0.14 and two native +0.07/-0.07 alkyl-N increments; NOT an explicit published tertiary-carbamate residue",
    "scope": "Neutral acyclic O-alkyl N,N-dialkyl carbamates; N alpha carbons CH3/CH2R/CHR2 with saturated C/H neighbours",
    "exclusions": "No H acid end, charged N, N-aryl, cyclic carbamate, O-aryl or direct N-C-O hemiaminal model; no N-C-C-O ether torsion repair",
    "bonded_model": "Native n3am0 equivalences only; no added proper or improper coefficients; all missing terms remain errors",
    "physical_validation": "Not established; source charges and numerical checks do not qualify conformations, hydrogen bonding or bulk properties",
}
