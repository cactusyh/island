"""Native acetal/ether types in saturated rings; preserve earlier profiles."""

from . import opls_polymer_v9 as v9


def typing(template):
    template = v9.typing(template)
    lines = []
    for line in template.splitlines():
        # v4 compared a string rule number to integers and never restricted
        # these aryl-amine rules. Apply the correction only in this profile.
        if line.split("\t")[0] in {"139", "250"}:
            line = line.replace("N(^6c)(C)", "N(^6c)(C(~*)(~*)(~*))")
        lines.append(line)
    template = "\n".join(lines) + "\n"
    saturated = "C(~*)(~*)(~*)"
    patterns = []
    for size in (5, 6, 7, 8):
        ring_c = f"^{size}{saturated}"
        ring_o = f"^{size}O({ring_c})"
        # Ring acetal with one endocyclic O and one alkoxy O. The extra
        # valence tests exclude esters/carbonates and unsaturated neighbors.
        for tail in ("H", saturated):
            patterns.append(
                ("c4o2", f"^{size}C({ring_o})({ring_c})(O({saturated}))({tail})")
            )
        # Both oxygens are in the ring (e.g. 1,3-dioxolane/dioxane).
        for tails in ("(H)(H)", f"({saturated})(H)", f"({saturated})({saturated})"):
            patterns.append(("c4o2", f"^{size}C({ring_o})({ring_o}){tails}"))
        # Native v4 already handles CH2 and CH ether ring carbons. Restore
        # the remaining quaternary saturated ring-carbon environment.
        patterns.append(
            ("c4oe", f"^{size}C({ring_o})({ring_c})({saturated})({saturated})")
        )
    rows = "".join(
        f"{9000 + i}\t{kind}\tC\t-\t-\t0\t{pattern}\n"
        for i, (kind, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rows + "ITEM\tEND\t# RULES")


def parameters(text):
    return v9.parameters(text)


def source_evidence(source):
    evidence = v9.source_evidence(source)
    ids = {186, 189, 190, 193, 194, 197}
    rows = {}
    for line in (source / evidence["asset"]).read_text().splitlines():
        c = line.split()
        if len(c) >= 6 and c[0].isdigit() and c[1].isdigit() and int(c[0]) in ids:
            rows[c[0]] = line
    if set(map(int, rows)) != ids:
        raise ValueError("Acetal source atom rows are incomplete")
    evidence["atom_rows"].update(rows)
    evidence["derivation"]["saturated_ring_acetals"] = {
        "charge": "C(O2)=0.4-0.1*nH; H(CO2)=0.1; ether O=-0.4",
        "domain": "Saturated 5-8 member cyclic acetals, H/saturated-C substituents; no new hemiacetal, sugar, aromatic acetal or carbonate model",
        "transfer": "Native c4o2/o2e increments and bonded terms; remaining missing junctions are errors",
    }
    evidence["v10_changes"] = {
        "numerical_changes_relative_to_v9": False,
        "typing": "Cyclic acetals/quaternary ether C; restrict unreachable v4 aryl-amine alpha C/H rules",
        "physical_validation": "not_established",
    }
    return evidence
