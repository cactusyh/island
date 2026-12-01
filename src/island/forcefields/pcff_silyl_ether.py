"""Local PCFF types for neutral saturated silyl ethers and dimethylsiloxy hydrides."""

import re

O_INCREMENT = -0.228621


def typing(text):
    marker = "\nprecedence:"
    if text.count(marker) != 1 or text.count("(o(osi") != 1:
        raise ValueError("Unexpected PCFF typing source")
    rules = """
type: sio
   template: (>Si(-O)(-C)(-C)(-H))
end_type

type: osk
   template: (>O(-Si(-C)(-C)(-*))(-C(-*)(-*)(-*)))
   atom_test: 5
       allowed_elements: O, C
   end_test
end_type
"""
    return text.replace(marker, rules + marker).replace("(o(osi", "(o(osk)(osi")


def parameters(text, increment):
    """Keep oxygen's valence and nonbonded classes, introduce one directed increment."""
    for section in ("atom_types", "equivalence", "auto_equivalence", "nonbond(9-6)"):
        start = re.search(rf"(?m)^#{re.escape(section)}\s", text).end()
        end = text.index("\n#", start)
        block = text[start:end]
        parent = next(
            line
            for line in block.splitlines()
            if len(line.split()) > 3
            and line.split()[2] == "o"
            and line.lstrip()[0].isdigit()
        )
        row = parent.split()
        row[2] = "osk"
        if section in ("equivalence", "auto_equivalence"):
            row[3] = "osk"
        if section == "auto_equivalence":
            row[4] = "osk"
        text = text[:end] + "\n " + " ".join(row) + "\n" + text[end:]
    marker = re.search(r"(?m)^\s*1\.0\s+4\s+osi\s+sio\s+-0\.2200[^\n]*", text)
    carbon = re.search(r"(?m)^\s*[\d.]+\s+\d+\s+c\s+o\s+([-\d.]+)\s+([-\d.]+)", text)
    if not marker or not carbon:
        raise ValueError("Missing parent increments")
    extra = f"\n 1.0 4 c osk {carbon[1]} {carbon[2]}\n 1.0 4 osk sio {increment:.6f} {-increment:.6f}\n"
    return text[: marker.end()] + extra + text[marker.end() :]
