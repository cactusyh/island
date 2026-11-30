"""Ring-context-specific aromatic fluorides on the source-bound OPLS v5 field.

Only isolated six-carbon aromatic rings carrying one, two or six F atoms are
covered. Other ring substituents must be H or saturated carbon. Distinct F
classes retain the different source charge models without a post-hoc charge
correction. The full ring environment is expressed in native EMC rules.
"""

from itertools import product

from . import opls_polymer_v5 as v5

# Number of ring-bound fluorines -> (C/F charge magnitude, C source, F source).
MODELS = {1: (0.22, 718, 719), 2: (0.20, 727, 728), 6: (0.13, 720, 721)}


def _arm(substituents):
    pattern = ""
    for external in reversed(substituents):
        # The final atom still has its other aromatic neighbor. Omitting it
        # makes this an incomplete coordination pattern in EMC's rule grammar.
        continuation = f"({pattern})" if pattern else "(^6:c)"
        pattern = f"^6:c({external}){continuation}"
    return pattern


def typing(template):
    template = v5.typing(template)
    patterns = [("c3a", "C", "^6c(^6:c)(^6:c)(F)")]
    for count in MODELS:
        for rest in product(("H", "C(~*)(~*)(~*)", "F"), repeat=5):
            if rest.count("F") != count - 1:
                continue
            # Two arms cover the other five ring atoms, including the opposite
            # position. Restricting every external neighbor excludes fused and
            # heteroaromatic rings and unsupported fluorination counts.
            center = f"^6c({_arm(rest[:2])})({_arm(rest[2:])})"
            patterns.append((f"f1a{count}", "F", f"F({center})"))
    template = template.replace("(?", "(?\n  (f1a1)\n  (f1a2)\n  (f1a6)", 1)
    rules = "".join(
        f"{5000 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rules + "ITEM\tEND\t# RULES")


def parameters(text):
    text = v5.parameters(text)
    marker = "FFDEPTH\t\t5\n"
    if text.count(marker) != 1:
        raise ValueError("OPLS rule-depth definition changed")
    # The opposite ring position's saturated substituent requires six shells.
    text = text.replace(marker, "FFDEPTH\t\t6\n")
    additions = {name: "" for name in ("MASS", "EQUIVALENCE", "NONBOND", "INCREMENT")}
    for count, (charge, _, reference) in MODELS.items():
        kind = f"f1a{count}"
        additions["MASS"] += (
            f"{kind}\t18.998\tF\t1\t0\t{reference}\tAromatic F, {count} F per ring\n"
        )
        additions["EQUIVALENCE"] += f"{kind}\t{kind}\t{kind}\tf1\tf1\tf1\tf1\n"
        additions["NONBOND"] += f"{kind}\t{kind}\t2.85\t0.061\n"
        additions["INCREMENT"] += f"c3a\t{kind}\t{charge}\t{-charge}\n"
    # Explicit instances of source torsion 165, ??-CA-CA-?? (in aromatic ring).
    # Keep the scope narrow instead of enabling a new global wildcard fallback.
    additions["TORSION"] = (
        "f1\tc3a\tc3a\tf1\t7.25\t2\t0\nf1\tc3a\tc3a\tc4\t7.25\t2\t0\n"
    )
    for section, rows in additions.items():
        marker = "ITEM\tEND\t# " + section + "\n"
        if text.count(marker) != 1:
            raise ValueError(f"OPLS source section changed: {section}")
        text = text.replace(marker, rows + marker)
    return text


def source_evidence(source):
    evidence = v5.source_evidence(source)
    ids = {718, 719, 720, 721, 727, 728}
    rows, torsions = {}, []
    for line in (source / evidence["asset"]).read_text().splitlines():
        columns = line.split()
        if (
            len(columns) >= 6
            and columns[0].isdigit()
            and columns[1].isdigit()
            and int(columns[0]) in ids
        ):
            rows[columns[0]] = line
        if line.startswith("165 ") and "??-CA-CA-??" in line:
            torsions.append(line)
    if set(map(int, rows)) != ids or len(torsions) != 1:
        raise ValueError("OPLS aromatic-fluoride source rows are incomplete")
    evidence["atom_rows"].update(rows)
    evidence["torsion_rows"] = torsions
    evidence["derivation"].update(
        aromatic_F="-0.22 (719), -0.20 (728), -0.13 (721) for 1,2,6 F per ring",
        aromatic_C_F="equal and opposite increment; rows 718,727,720",
        aromatic_F_LJ="sigma=2.85, epsilon=0.061 (719,728,721)",
        aromatic_ring_torsion="165: V2=7.25; F-CA-CA-F and F-CA-CA-CT are explicit instances",
    )
    evidence["bonded_terms_changed"] = True
    evidence["added_bonded_terms"] = ["F-CA-CA-F", "F-CA-CA-CT"]
    evidence["rule_depth"] = {"old": 5, "new": 6}
    return evidence
