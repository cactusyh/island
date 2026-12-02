"""Check native carbamate residues, numerical consistency and acid typing traces."""

import argparse
import json
import os
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.epoxy.chemistry import monomer
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc import _field_sources
from island.forcefields.emc_typing_audit import trace_typing
from island.forcefields.opls_polymer_v4 import SOURCE_SHA256
from scripts.check_opls_polymer_profile import source_atoms, typed_atoms
from scripts.validate_j107 import numerical_check


def audit(field, out):
    out.mkdir(parents=True, exist_ok=False)
    root, _, _, hashes = _field_sources("opls/2024/opls-aa", None, field)
    source = field / "opls/2024/opls-aa.define"
    text = source.read_text()
    boss = root / "field/opls/2024/src/oplsaa.par"
    manifest = json.loads((field / "profile.json").read_text())
    if manifest["profile"] != "opls-source-domains-v1" or any(
        manifest["installed"].get(name) != value for name, value in hashes.items()
    ):
        raise ValueError(
            "Audit requires an unmodified opls-source-domains-v1 installation"
        )
    if sha256(boss.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("BOSS source differs from pinned identity")
    report = {
        "profile": "opls-source-domains-v1",
        "field_sha256": hashes,
        "boss_sha256": sha256(boss.read_bytes()).hexdigest(),
        "source_controls": [],
        "traces": [],
    }
    for res, smi in [
        ("ETCA", "CCOC(=O)N"),
        ("MECA", "CCOC(=O)NC"),
        ("PMCA", "COC(=O)Nc1ccccc1"),
    ]:
        mol = monomer(smi, 2026)
        expected = source_atoms(text, res, mol)
        actual = typed_atoms(assign_polymer_parameters(mol, "opls", field_dir=field))
        assert actual.keys() == expected.keys()
        assert all(
            actual[k][0] == expected[k][0] and abs(actual[k][1] - expected[k][1]) < 1e-8
            for k in expected
        ), (res, actual, expected)
        numeric = numerical_check(
            mol,
            "opls",
            field,
            out / res,
            os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            ewald_accuracy=1e-10,
            coulomb_table=False,
        )
        report["source_controls"].append(
            {
                "residue": res,
                "smiles": smi,
                "atoms": len(actual),
                "source_types_and_charges_exact": True,
                "numerical": numeric,
            }
        )
        (out / "results.json").write_text(json.dumps(report, indent=2) + "\n")
        print(res, "source and numerical passed", flush=True)
    for name, smi in [
        ("acid-primary", "NC(=O)O"),
        ("acid-methyl", "CNC(=O)O"),
        ("acid-phenyl", "O=C(O)Nc1ccccc1"),
        ("acid-tertiary", "CN(C)C(=O)O"),
    ]:
        for order in ("input", "reverse"):
            t = trace_typing(
                Chem.MolFromSmiles(smi),
                "opls",
                out / (name + "-" + order),
                field_dir=field,
                traversal=order,
            )
            t.update(case=name, traversal=order)
            report["traces"].append(t)
            print(
                name,
                order,
                t["typed_complete"],
                t["native_application_exit_code"],
                flush=True,
            )
        report_path = out / "results.json"
        report_path.write_text(json.dumps(report, indent=2) + "\n")
    for first, second in zip(
        report["traces"][::2], report["traces"][1::2], strict=True
    ):
        assert first["typed_complete"] and second["typed_complete"]
        assert first["atoms"] == second["atoms"]
        assert first["native_application_exit_code"] != 0
        assert second["native_application_exit_code"] != 0
    lines = []
    for path in (
        source,
        boss,
        field / "opls/2024/opls-aa.top",
        field / "opls/2024/opls-aa.prm",
    ):
        selected = []
        for i, line in enumerate(path.read_text().splitlines(), 1):
            if any(
                token in line.lower()
                for token in ("carbamat", "carbamic", "etca", "meca", "pmca")
            ):
                selected.append({"line": i, "text": line})
        lines.append(
            {
                "file": path.name,
                "sha256": sha256(path.read_bytes()).hexdigest(),
                "selected_rows": selected,
            }
        )
    report["source_keyword_inventory"] = lines
    (out / "results.json").write_text(json.dumps(report, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    audit(args.field, args.out)


if __name__ == "__main__":
    main()
