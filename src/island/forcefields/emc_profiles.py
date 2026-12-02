"""Install explicitly selected typing profiles on a pinned EMC distribution."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from .emc import _field_sources

PCFF = {
    "cff/pcff/pcff.frc": "22974f591c98016c62e6986d8ca831713dbde38a203ed0e5805409b17fb00013",
    "cff/pcff/pcff_templates.dat": "c43b923bab8e68cf534902c79e54de01b502e6e25dd653910ba2aa41f06c45e6",
}


def carboxamide(template):
    # Both the carbonyl carbon and the amide N have explicit native PCFF types.
    rule = """type: n
    ! neutral carboxamide nitrogen (carbonyl substituent is C)
    template: (>N(-C(=O)(-C))(-*)(-*))
    atom_test:1
      formal_charge:0
      aromaticity:NON_AROMATIC
    end_test
end_type

"""
    return template.replace("precedence:", rule + "precedence:").replace(
        "(na(n3m)(n4m)(n_2))", "(na(n)(n3m)(n4m)(n_2))"
    )


OPLS = {
    "opls/2024/opls-aa.define": "ad94996fb33f437053b46c42af192987e435fdfdad14106a37c216805e48a922",
    "opls/2024/opls-aa.prm": "a0becae1a8f4d9faf9a419d8cc626ce44c2fb6b364838607dc1aa11c8aeba469",
    "opls/2024/opls-aa.top": "f46d83cc2da20d803a9f24f0aa5ac2ca1393d027d20e845c352d7516c42acbc1",
}


def epoxy_amine(template):
    # Native types from EOXI, ANIS, EMET and the primary/secondary/tertiary
    # aliphatic amine residues. Extend graph matching to substituted rings.
    rules = """1000	c4oe	C	-	-	0	^3C(^3C)(^3O)(C)(H)
1001	c4oe	C	-	-	0	C(O(^6c))(C)(H)(H)
1002	c4oe	C	-	-	0	C(O(^6c))(^3C)(H)(H)
1003	c4n	C	-	-	0	^6C(^6C)(^6C)(N)(H)
1004	c4n	C	-	-	0	C(N)(C)(H)(H)
1005	h1n	H	-	-	0	H(N(^6C)(H))
1006	h1n	H	-	-	0	H(N(^6C)(C))
1007	h1n	H	-	-	0	H(N(C)(H))
1008	h1cn	H	-	-	0	H(^6C(^6C)(^6C)(N))
1009	h1cn	H	-	-	0	H(C(N)(C)(H))
1010	c4oe	C	-	-	0	C(O(C))(C)(H)(H)
"""
    end = "ITEM\tEND\t# RULES"
    return template.replace(end, rules + end)


def polymer_opls(template):
    """Extend native ester/ether and N-alkyl amide contexts from source residues."""
    template = epoxy_amine(template)
    # MACE's methyl ester H rule must retain its carbonyl environment.
    # The original short pattern also matches the different EMET/DMET H type.
    template = template.replace(
        "256\th1co\tH\tMACE\tH31\t0\tH(C(O)(H)(H))",
        "256\th1co\tH\tMACE\tH31\t0\tH(C(O(C(=O)(*)))(H)(H))",
    )
    patterns = [
        ("c4oe", "C", "C(O(C))(C)(C)(H)"),
        ("c4oe", "C", "C(O(C))(C)(C)(C)"),
        ("c4oe", "C", "C(O(C))(H)(H)(H)"),
        ("h1co", "H", "H(C(C)(C)(O(C(=O)(*))))"),
        ("c4n", "C", "C(N(C(C)(H)(H))(H))(H)(H)(H)"),
    ]
    for other in ("H", "C"):
        nitrogen = f"N(C(=O)(*))({other})"
        for substituents in ("(H)(H)(H)", "(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
            patterns.append(("c4", "C", f"C({nitrogen}){substituents}"))
        for substituents in ("(H)(H)", "(C)(H)", "(C)(C)"):
            patterns.append(("h1", "H", f"H(C({nitrogen}){substituents})"))
    rules = "".join(
        f"{1100 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rules + "ITEM\tEND\t# RULES")


def polymer_opls_v2(template):
    """Source-defined alkyl halide, neutral amine and aryl ether contexts.

    Numerical parameters remain byte-identical. ETCL/ETBR/ETIO, MEAN/DMAN/
    TMAN and ANIS supply the native types and increments; their MASS entries
    explicitly identify the corresponding chemical classes.
    """
    template = polymer_opls(template)
    # Two stock generic c4 rules override chloro-alkane typing at substituted
    # carbons but c4/cl1 has no increment. Use the declared chloro-alkane type.
    for number in (91, 97):
        old = f"{number}\tc4\tC\t-\t-\t0\t"
        if template.count(old) != 1:
            raise ValueError("Chloro-alkane source rule changed")
        template = template.replace(old, f"{number}\tc4cl\tC\t-\t-\t0\t")
    patterns = []
    for atom, kind in (("[Br]", "c4br"), ("I", "c4i")):
        for tails in ("(C)(C)(H)", "(C)(C)(C)"):
            patterns.append((kind, "C", f"C({atom}){tails}"))
    # All carbon branches attached to N are saturated, with four neighbors;
    # this excludes carbonyl C, aromatic c, nitriles and charged N contexts.
    for nitrogen in (
        "N(H)(H)",
        "N(C(~*)(~*)(~*))(H)",
        "N(C(~*)(~*)(~*))(C(~*)(~*)(~*))",
    ):
        for tails in ("(H)(H)(H)", "(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
            patterns.append(("c4n", "C", f"C({nitrogen}){tails}"))
        for tails in ("(H)(H)", "(C)(H)", "(C)(C)"):
            patterns.append(("h1cn", "H", f"H(C({nitrogen}){tails})"))
    for tails in ("(C)(C)(H)", "(C)(C)(C)"):
        patterns.append(("c4oe", "C", f"C(O(^6c)){tails}"))
    rules = "".join(
        f"{1200 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rules + "ITEM\tEND\t# RULES")


def polymer_pcff_v2(template):
    """Use native amide/urethane types also at formyl ends and aryl junctions."""
    template = carboxamide(template)
    rules = """type: n
    ! formamide end: native amide n, not sp3 amine na
    template: (>N(-C(=O)(-H))(-*)(-*))
    atom_test:1
      formal_charge:0
      aromaticity:NON_AROMATIC
    end_test
end_type

type: n_2
    ! neutral primary/secondary carbamate: pcff.frc urethane type
    template: (>N(-C(=O)(-O))(-H)(-*))
    atom_test:1
      formal_charge:0
      aromaticity:NON_AROMATIC
    end_test
    atom_test:6
      allowed_elements:C,H
    end_test
end_type

type: hn2
    ! hydrogen on the same neutral carbamate nitrogen
    template: (>H(-N(-C(=O)(-O))(-*)))
    atom_test:2
      formal_charge:0
      aromaticity:NON_AROMATIC
    end_test
    atom_test:6
      allowed_elements:C,H
    end_test
end_type

"""
    return template.replace("precedence:", rules + "precedence:")


def polymer_opls_v3(template):
    """Constrain amine rules and extend source-defined alkyl sulfide contexts.

    Broad N-neighbor rules previously also selected amide alpha carbons.
    The v2 saturated-neutral-N rules supply their chemically scoped replacement.
    Numerical parameters and charge increments remain unchanged.
    """
    template = polymer_opls_v2(template)
    remove = {141, 142, 143, 148, 247, 248, 252, 1003, 1004, 1008, 1009}
    template = "\n".join(
        line
        for line in template.split("\n")
        if not (line.split("\t")[0].isdigit() and int(line.split("\t")[0]) in remove)
    )
    patterns = []
    # MEAL/DMAL/BNAM retain neutral aryl amine coverage; exclude carbonyl N.
    for nitrogen in ("N(^6c)(H)", "N(^6c)(C(~*)(~*)(~*))"):
        for tails in ("(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
            patterns.append(("c4n", "C", f"C({nitrogen}){tails}"))
    for nitrogen in (
        "N(H)(H)",
        "N(C(~*)(~*)(~*))(H)",
        "N(C(~*)(~*)(~*))(C(~*)(~*)(~*))",
    ):
        patterns.append(("c4n", "C", f"C(^6c)({nitrogen})(H)(H)"))
        patterns.append(("h1cn", "H", f"H(C(^6c)({nitrogen})(H))"))
    # A saturated ring carbon on the other side of an exocyclic amine (PACM
    # reaction products, for example) needs an explicit ring label as well.
    saturated = ["C(~*)(~*)(~*)"] + [f"^{r}C(~*)(~*)(~*)" for r in (5, 6, 7, 8)]
    for i, first in enumerate(saturated):
        nitrogens = ([f"N({first})(H)"] if i else []) + [
            f"N({first})({second})"
            for j, second in enumerate(saturated[i:], i)
            if i or j
        ]
        for nitrogen in nitrogens:
            for tails in ("(H)(H)(H)", "(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
                patterns.append(("c4n", "C", f"C({nitrogen}){tails}"))
            for tails in ("(H)(H)", "(C)(H)", "(C)(C)"):
                patterns.append(("h1cn", "H", f"H(C({nitrogen}){tails})"))
    # DMES/EMES/MESH/DMSO/MSME define c4s and their separate sulfur types.
    for sulfur in ("S(C)", "S(H)", "S(C)(=O)", "S(C)(=O)(=O)"):
        for tails in ("(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
            patterns.append(("c4s", "C", f"C({sulfur}){tails}"))
    # Ring labels are required by EMC when the alkyl ether carbon is cyclic.
    for ring in (5, 6, 7, 8):
        patterns.append(("c4oe", "C", f"^{ring}C(^{ring}C)(^{ring}C)(O(C))(H)"))
        for tails in ("(H)(H)(H)", "(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
            patterns.append(("c4oe", "C", f"C(O(^{ring}C)){tails}"))
        for nitrogen in (
            "N(H)(H)",
            "N(C(~*)(~*)(~*))(H)",
            "N(C(~*)(~*)(~*))(C(~*)(~*)(~*))",
        ):
            patterns.append(
                ("c4n", "C", f"^{ring}C(^{ring}C)(^{ring}C)({nitrogen})(H)")
            )
            patterns.append(
                ("h1cn", "H", f"H(^{ring}C(^{ring}C)(^{ring}C)({nitrogen}))")
            )
    rules = "".join(
        f"{1300 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rules + "ITEM\tEND\t# RULES")


def _install_extension(extension, directory, emc_root, prefix="opls/2024/opls-aa."):
    """Derive an opt-in research field from the already verified parent."""
    out = Path(directory)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        raise FileExistsError(out)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "fields"
        manifest = install(extension.PARENT, stage, emc_root=emc_root)
        parent_hashes = dict(manifest["installed"])
        for suffix, transform in extension.EDITS.items():
            name = prefix + suffix
            path = stage / name
            raw = transform(path.read_text()).encode()
            path.write_bytes(raw)
            manifest["installed"][name] = sha256(raw).hexdigest()
        lineage = manifest.setdefault("research_extensions", [])
        lineage.append(
            {
                "profile": extension.PROFILE,
                "parent": extension.PARENT,
                "parent_installed": parent_hashes,
                "evidence": extension.EVIDENCE,
            }
        )
        manifest.update(
            profile=extension.PROFILE,
            parent_profile=extension.PARENT,
            parent_installed=parent_hashes,
            extension=extension.EVIDENCE,
            model_status=extension.EVIDENCE.get(
                "model_status", "experimental_qm_fit_not_standard_opls"
            ),
        )
        (stage / "profile.json").write_text(json.dumps(manifest, indent=2) + "\n")
        stage.rename(out)
    return manifest


def install(profile, directory, *, emc_root=None):
    if profile == "opls-tertiary-carbamate-research-v1":
        from . import opls_tertiary_carbamate

        opls_tertiary_carbamate.validate_source(
            _field_sources("opls/2024/opls-aa", emc_root, None)[2]
        )
        return _install_extension(opls_tertiary_carbamate, directory, emc_root)
    if profile == "pcff-phosphate-typing-v1":
        from . import pcff_phosphate_typing

        return _install_extension(
            pcff_phosphate_typing, directory, emc_root, prefix="cff/pcff/"
        )
    if profile == "opls-phosphate-ions-v1":
        from . import opls_phosphate_ions

        opls_phosphate_ions.validate_source(
            _field_sources("opls/2024/opls-aa", emc_root, None)[2]
        )
        return _install_extension(opls_phosphate_ions, directory, emc_root)
    if profile == "opls-silyl-ether-research-v1":
        from . import opls_silyl_ether

        return _install_extension(opls_silyl_ether, directory, emc_root)
    if profile == "opls-source-domains-v1":
        from . import opls_source_domains

        return _install_extension(opls_source_domains, directory, emc_root)
    if profile == "opls-methylphosphonate-v1":
        from . import opls_methylphosphonate

        source = _field_sources("opls/2024/opls-aa", emc_root, None)[2]
        opls_methylphosphonate.validate_source(source)
        return _install_extension(opls_methylphosphonate, directory, emc_root)
    if profile == "pcff-benzyl-ester-research-v1":
        from . import pcff_benzyl_ester

        return _install_extension(pcff_benzyl_ester, directory, emc_root, "cff/pcff/")
    if profile == "opls-aryl-formamide-research-v1":
        from . import opls_formamide

        return _install_extension(opls_formamide, directory, emc_root)
    if profile == "pcff-vinyl-siloxane-v1":
        from . import pcff_vinyl_siloxane

        return _install_extension(pcff_vinyl_siloxane, directory, emc_root, "cff/pcff/")
    if profile == "opls-siloxane-research-v1":
        from . import opls_siloxane

        return _install_extension(opls_siloxane, directory, emc_root)
    if profile == "opls-epoxy-thiol-v1":
        from . import opls_epoxy_thiol

        return _install_extension(opls_epoxy_thiol, directory, emc_root)
    if profile == "opls-para-bromo-aryl-ether-v1":
        from . import opls_bromo_aryl_ether

        return _install_extension(opls_bromo_aryl_ether, directory, emc_root)
    if profile == "opls-polymer-research-j131":
        from . import opls_polymer_research

        return _install_extension(opls_polymer_research, directory, emc_root)
    if profile == "opls-imide-fit-v1":
        from . import opls_imide_fit

        return _install_extension(opls_imide_fit, directory, emc_root)
    if profile == "opls-cyclic-aryl-ether-v1":
        from . import opls_cyclic_aryl_ether

        return _install_extension(opls_cyclic_aryl_ether, directory, emc_root)
    if profile == "opls-fluoro-bridge-v1":
        from . import opls_fluoro_bridge

        return _install_extension(opls_fluoro_bridge, directory, emc_root)
    if profile in (
        "opls-polymer-v4",
        "opls-polymer-v5",
        "opls-polymer-v6",
        "opls-polymer-v7",
        "opls-polymer-v8",
        "opls-polymer-v9",
        "opls-polymer-v10",
        "opls-junction-research-v1",
        "opls-junction-research-v2",
        "opls-nitrile-fit-v1",
        "opls-imide-research-v1",
    ):
        if profile == "opls-imide-research-v1":
            from .opls_imide import parameters, typing
        elif profile == "opls-nitrile-fit-v1":
            from .opls_nitrile_fit import parameters, typing
        elif profile == "opls-junction-research-v2":
            from .opls_nitrile_junction import parameters, typing
        elif profile == "opls-junction-research-v1":
            from .opls_junction_research import parameters, typing
        elif profile == "opls-polymer-v10":
            from .opls_polymer_v10 import parameters, typing
        elif profile == "opls-polymer-v9":
            from .opls_polymer_v9 import parameters, typing
        elif profile == "opls-polymer-v8":
            from .opls_polymer_v8 import parameters, typing
        elif profile == "opls-polymer-v7":
            from .opls_polymer_v7 import parameters, typing
        elif profile == "opls-polymer-v6":
            from .opls_polymer_v6 import parameters, typing
        elif profile == "opls-polymer-v5":
            from .opls_polymer_v5 import parameters, typing
        else:
            from .opls_polymer_v4 import parameters, typing

        field, pins, edits = (
            "opls/2024/opls-aa",
            OPLS,
            {
                "opls/2024/opls-aa.top": lambda text: typing(polymer_opls_v3(text)),
                "opls/2024/opls-aa.prm": parameters,
            },
        )
    elif profile == "pcff-silyl-ether-v1":
        from . import pcff_silyl_ether

        field, pins, edits = (
            "pcff",
            PCFF,
            {
                "cff/pcff/pcff_templates.dat": lambda text: pcff_silyl_ether.typing(
                    polymer_pcff_v2(text)
                ),
                "cff/pcff/pcff.frc": lambda text: pcff_silyl_ether.parameters(
                    text, pcff_silyl_ether.O_INCREMENT
                ),
            },
        )
    elif profile == "pcff-polymer-v2":
        field, pins, edits = (
            "pcff",
            PCFF,
            {"cff/pcff/pcff_templates.dat": polymer_pcff_v2},
        )
    elif profile == "opls-polymer-v3":
        field, pins, edits = (
            "opls/2024/opls-aa",
            OPLS,
            {"opls/2024/opls-aa.top": polymer_opls_v3},
        )
    elif profile == "opls-polymer-v2":
        field, pins, edits = (
            "opls/2024/opls-aa",
            OPLS,
            {"opls/2024/opls-aa.top": polymer_opls_v2},
        )
    elif profile == "opls-polymer-v1":
        field, pins, edits = (
            "opls/2024/opls-aa",
            OPLS,
            {"opls/2024/opls-aa.top": polymer_opls},
        )
    elif profile == "opls-epoxy-amine-v1":
        field, pins, edits = (
            "opls/2024/opls-aa",
            OPLS,
            {"opls/2024/opls-aa.top": epoxy_amine},
        )
    elif profile == "pcff-carboxamide-v1":
        field, pins, edits = "pcff", PCFF, {"cff/pcff/pcff_templates.dat": carboxamide}
    else:
        raise ValueError(f"Unknown EMC profile: {profile}")
    _, _, source, hashes = _field_sources(field, emc_root, None)
    if hashes != pins:
        raise ValueError("Installed field differs from the validated source")
    extra_source = None
    if profile in (
        "opls-polymer-v4",
        "opls-polymer-v5",
        "opls-polymer-v6",
        "opls-polymer-v7",
        "opls-polymer-v8",
        "opls-polymer-v9",
        "opls-polymer-v10",
        "opls-junction-research-v1",
        "opls-junction-research-v2",
        "opls-nitrile-fit-v1",
        "opls-imide-research-v1",
    ):
        if profile == "opls-imide-research-v1":
            from .opls_imide import source_evidence
        elif profile == "opls-nitrile-fit-v1":
            from .opls_nitrile_fit import source_evidence
        elif profile == "opls-junction-research-v2":
            from .opls_nitrile_junction import source_evidence
        elif profile == "opls-junction-research-v1":
            from .opls_junction_research import source_evidence
        elif profile == "opls-polymer-v10":
            from .opls_polymer_v10 import source_evidence
        elif profile == "opls-polymer-v9":
            from .opls_polymer_v9 import source_evidence
        elif profile == "opls-polymer-v8":
            from .opls_polymer_v8 import source_evidence
        elif profile == "opls-polymer-v7":
            from .opls_polymer_v7 import source_evidence
        elif profile == "opls-polymer-v6":
            from .opls_polymer_v6 import source_evidence
        elif profile == "opls-polymer-v5":
            from .opls_polymer_v5 import source_evidence
        else:
            from .opls_polymer_v4 import source_evidence

        extra_source = source_evidence(source)
    out = Path(directory)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        raise FileExistsError(out)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "fields"
        stage.mkdir()
        result = {}
        for name in hashes:
            path = stage / name
            path.parent.mkdir(parents=True, exist_ok=True)
            raw = (
                edits[name]((source / name).read_text()).encode()
                if name in edits
                else (source / name).read_bytes()
            )
            path.write_bytes(raw)
            result[name] = sha256(raw).hexdigest()
        manifest = {"profile": profile, "base": hashes, "installed": result}
        if profile == "pcff-silyl-ether-v1":
            manifest.update(
                parent_profile="pcff-polymer-v2",
                numerical_parameters_changed=True,
                model_status="research",
                oxygen_increment_e=pcff_silyl_ether.O_INCREMENT,
                reference="J139 HF/6-31G* ESP; osk/sio directed increment",
                limitations=[
                    "Class-II equivalences inherited from native ether oxygen; bulk validation chemistry-specific"
                ],
            )
        if extra_source is not None:
            manifest.update(
                numerical_parameters_changed=True,
                additional_source=extra_source,
                source_basis=[
                    "BOSS atom rows 760-768,987-988",
                    "DMET",
                    "EMET",
                    "THAN",
                    "DPSO",
                    "DPHS",
                    "PROE",
                ],
                limitations=[
                    "No general tertiary-imide model",
                    "Missing bonded terms remain errors",
                    "Typing transfer and successful MD are not bulk-property validation",
                ],
            )
        if profile in (
            "opls-polymer-v5",
            "opls-polymer-v6",
            "opls-polymer-v7",
            "opls-polymer-v8",
            "opls-polymer-v9",
            "opls-polymer-v10",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["source_basis"].append("BOSS aliphatic nitrile atom rows 753-759")
            manifest["limitations"].extend(
                [
                    "Nitrile extension requires saturated C/H substituents on alpha carbon",
                    "No new aromatic, conjugated, benzyl or geminal-dinitrile model",
                    "Neighboring functional groups still require all junction terms",
                ]
            )
        if profile in (
            "opls-polymer-v6",
            "opls-polymer-v7",
            "opls-polymer-v8",
            "opls-polymer-v9",
            "opls-polymer-v10",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["source_basis"].extend(
                [
                    "BOSS aromatic fluoride atom rows 718-721,727-728",
                    "BOSS aromatic-ring torsion 165",
                ]
            )
            manifest["limitations"].extend(
                [
                    "Aromatic fluoride models require isolated six-carbon rings with 1,2,6 F atoms",
                    "Other substituents on these rings must be H or saturated carbon",
                    "No new model for 3-5 aryl F, mixed halogens, heteroaromatics or perfluoroalkanes",
                ]
            )
        if profile in (
            "opls-polymer-v7",
            "opls-polymer-v8",
            "opls-polymer-v9",
            "opls-polymer-v10",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["source_basis"].append(
                "BOSS bromobenzene atom rows 729/730 and ring torsion 165"
            )
            manifest["limitations"].append(
                "Bromobenzene transfer: one Br per isolated ring, other substituents H/saturated C only"
            )
        if profile in (
            "opls-polymer-v8",
            "opls-polymer-v9",
            "opls-polymer-v10",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["source_basis"].append(
                "BOSS imide atom rows 251-259 and native IMID residue"
            )
            manifest["limitations"].append(
                "v8 only transfers N-H saturated five-membered imides; no N-substituted or phthalimide model"
            )
        if profile in (
            "opls-polymer-v9",
            "opls-polymer-v10",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["source_basis"].append("BOSS neutral pyridine atom rows 520-526")
            manifest["limitations"].append(
                "v9 adds only unsubstituted neutral pyridine; no alkyl/aryl substituted, fused, charged or pyridyl-polymer model"
            )
        if profile in (
            "opls-polymer-v10",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["source_basis"].append(
                "BOSS acetal atom rows 186,189,190,193,194,197"
            )
            manifest["limitations"].append(
                "Cyclic acetal typing transfer is not a validated carbohydrate model"
            )
        if profile in (
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["model_status"] = "experimental_analogy_not_standard_opls"
            manifest["limitations"].append(
                "Two explicitly enumerated aryl junction torsion analogies; no fitted or physically validated extension"
            )
        if profile in (
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
        ):
            manifest["limitations"] = [
                "Aliphatic nitrile typing remains saturated-alpha-C/H only; v2 separately extends the terminal proper convention for existing benzonitrile types"
                if value
                == "No new aromatic, conjugated, benzyl or geminal-dinitrile model"
                else value
                for value in manifest["limitations"]
            ]
            manifest["source_basis"].append(
                "BOSS benzonitrile 260-262 and terminal nitrile zero-proper convention 242"
            )
            manifest["limitations"].append(
                "Terminal aromatic nitrile zero proper is an explicit convention transfer, not a recovered aromatic source row or finite-bend validation"
            )
        if profile in ("opls-nitrile-fit-v1", "opls-imide-research-v1"):
            manifest["model_status"] = "experimental_qm_fit_not_standard_opls"
            manifest["limitations"] = [
                "Inherited aryl junction torsion analogies remain unfitted and not physically validated"
                if value
                == "Two explicitly enumerated aryl junction torsion analogies; no fitted or physically validated extension"
                else value
                for value in manifest["limitations"]
            ]
            manifest["source_basis"].append(
                "J125 conditional one-parameter aromatic nitrile bend fit"
            )
            manifest["limitations"].append(
                "Small-molecule same-geometry calibration; no new chemical types or bulk-property validation"
            )
        if profile == "opls-imide-research-v1":
            manifest["limitations"] = [
                v
                for v in manifest["limitations"]
                if not v.startswith(
                    (
                        "No general tertiary-imide",
                        "v8 only",
                        "Small-molecule same-geometry",
                    )
                )
            ]
            manifest["source_basis"].append(
                "J126 joint imide ESP increments, native OPLS bonded transfers and planar impropers 160/161"
            )
            manifest["limitations"].append(
                "Final-graph imide research model. Substituent transfer and bulk-property accuracy require validation."
            )
        if profile in ("pcff-polymer-v2", "opls-polymer-v3"):
            manifest["numerical_parameters_changed"] = False
            manifest["source_basis"] = (
                [
                    "pcff.frc atom_types n/n_2",
                    "native amide/urethane increments and class-II terms",
                ]
                if profile == "pcff-polymer-v2"
                else [
                    "NMAM",
                    "DMAM",
                    "MECA",
                    "MEAL",
                    "DMAL",
                    "BNAM",
                    "DMES",
                    "EMES",
                    "MESH",
                    "DMSO",
                    "MSME",
                ]
            )
        if profile == "opls-polymer-v2":
            manifest["source_residues"] = [
                "ETCL",
                "ETBR",
                "ETIO",
                "MEAN",
                "DMAN",
                "TMAN",
                "ANIS",
            ]
            manifest["numerical_parameters_changed"] = False
        (stage / "profile.json").write_text(json.dumps(manifest, indent=2) + "\n")
        stage.rename(out)
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile")
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(install(args.profile, args.directory), indent=2))
