"""J127 conditional local fit to J126 same-geometry imide energies."""

PARENT = "opls-imide-research-v1"

PROFILE = "opls-imide-fit-v1"
# Original classes remain available for every other J126 model.
FITS = {
    "dm": ("n3amD", 1.38342, ("c4", "c3o", "n3amD", "c3o"), "1.59698 1 0 -1.82477 2 0"),
    "pa": ("n3amP", 1.38964, ("c3a", "c3a", "n3amP", "c3o"), "2.3025 2 0 0.30026 4 0"),
    "sm": ("n3amS", 1.335, ("c3o", "n3amS", "c4", "c4"), "3.62832 2 0 -1.32638 4 0"),
}


def parameters(text, *, models=tuple(FITS)):
    for model in models:
        alias, length, target, coeff = FITS[model]
        n = "ni" + model
        original = [n, n, n, "n3am0", "n3am0", "n3amI", "n3am0"]
        old = "\t".join(original) + "\n"
        if text.count(old) != 1:
            raise ValueError("Imide equivalence changed")
        original[3], original[5] = alias, alias
        text = text.replace(old, "\t".join(original) + "\n")
        for section, parent, arity in [
            ("BOND", "n3am0", 2),
            ("TORSION", "n3amI", 4),
            ("TORSION_AUTO", "n3amI", 4),
        ]:
            marker = "ITEM\tEND\t# " + section + "\n"
            table = text.split("ITEM\t" + section + "\n", 1)[1].split(marker, 1)[0]
            records = []
            for line in table.splitlines():
                fields = line.split()
                if parent not in fields[:arity]:
                    continue
                kinds = tuple(alias if t == parent else t for t in fields[:arity])
                if section == "TORSION" and target in (kinds, kinds[::-1]):
                    continue
                args = fields[arity:]
                if section == "BOND" and set(kinds) == {"c3o", alias}:
                    if args != ["490", "1.335"]:
                        raise ValueError("Imide bond calibration reference changed")
                    args = ["490", str(length)]
                records.append("\t".join((*kinds, *args)))
            if section == "TORSION":
                records.append("\t".join((*target, *coeff.split())))
            text = text.replace(marker, "".join(r + "\n" for r in records) + marker, 1)
    return text


EDITS = {"prm": parameters}
EVIDENCE = {
    "fit": FITS,
    "protocol": "J126 equal-geometry Fourier residual fit; selected N-acyl equilibrium bond lengths corrected against paired constrained minima",
    "physical_validation": "not_established",
}
