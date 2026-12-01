"""Audit phosphonate chemical identity before expanding source typing."""

import argparse
import json
import re
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.forcefields.emc import _field_sources
from island.forcefields.opls_methylphosphonate import SOURCE_ROWS, validate_source


def audit():
    _, _, source, hashes = _field_sources("opls/2024/opls-aa", None, None)
    validate_source(source)
    raw = (source / "opls/2024/opls-aa.define").read_text()
    match = re.search(
        r"(?ms)^RESI\s+DMMP\s+(-?[\d.]+)\s.*?(?=^ITEM\s+END\s+# STREAM)", raw
    )
    if not match:
        raise ValueError("Missing native DMMP residue")
    atoms = [
        line.split() for line in match[0].splitlines() if line.startswith("ATOM\t")
    ]
    graph = "COP(=O)(OC)C"
    return {
        "native_field_sha256": hashes,
        "native_DMMP": {
            "declared_charge": float(match[1]),
            "atom_charge_sum": sum(float(r[3]) for r in atoms),
            "graph_smiles": graph,
            "graph_formal_charge": Chem.GetFormalCharge(Chem.MolFromSmiles(graph)),
            "status": "source_chemical_identity_mismatch_do_not_transfer_to_neutral_DMMP",
        },
        "BOSS_450_456": {
            "source_sha256": sha256(
                (source / "opls/2024/src/oplsaa.par").read_bytes()
            ).hexdigest(),
            "source_label": "MePO3Me-",
            "graph_smiles": "COP(=O)([O-])C",
            "formal_charge": -1,
            "charge_sigma_epsilon": SOURCE_ROWS,
            "reconstructed_charge": SOURCE_ROWS[450][0]
            + 2 * SOURCE_ROWS[451][0]
            + SOURCE_ROWS[452][0]
            + SOURCE_ROWS[453][0]
            + 3 * SOURCE_ROWS[454][0]
            + SOURCE_ROWS[455][0]
            + 3 * SOURCE_ROWS[456][0],
        },
        "unresolved": [
            "neutral phosphonate esters",
            "phosphine oxides",
            "polymer phosphoester junctions",
            "direct Si-X OPLS typing",
            "independent GAFF/GAFF2 silicon parameters",
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.parse_args().out.write_text(json.dumps(audit(), indent=2, allow_nan=False) + "\n")
