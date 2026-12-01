"""Run the upstream repeat-unit builder on named pure fields, without fallback."""

import argparse
import importlib.util
import json
import os
import shutil
from hashlib import sha256
from pathlib import Path

from island.forcefields.emc import _field_sources
from island.forcefields.polyjarvis_fields import PATCHED, install_polyjarvis_opls


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--checkout", type=Path, required=True)
    p.add_argument("--emc-root", type=Path, required=True)
    p.add_argument(
        "--cases", type=Path, help="Optional JSON object of case IDs and repeat PSMILES"
    )
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    source = args.checkout / "mcp-servers/mcp-emc-server/smiles_to_emc.py"
    root = out / "emc"
    root.mkdir()
    for item in ["bin", "scripts", "templates", "lib", "field"]:
        shutil.copytree(args.emc_root / item, root / item)
    patched = install_polyjarvis_opls(out / "published", checkout=args.checkout)
    dest = root / "field/opls/2024"
    for filename, expected in PATCHED.items():
        shutil.copyfile(patched / "opls/2024" / filename, dest / filename)
        if sha256((dest / filename).read_bytes()).hexdigest() != expected:
            raise ValueError("Unverified upstream field")
    os.environ["EMC_ROOT"] = str(root)
    spec = importlib.util.spec_from_file_location("upstream_smiles_to_emc", source)
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    rows = []
    cases = {"PE": "*CC*", "PI873": "*C1Oc2ccccc2C1*"}
    for case in ("pi543_bridge_j129", "pi970_bridge_j129"):
        recipe = json.loads(
            (Path("examples/validation") / (case + ".json")).read_text()
        )
        comp = recipe["components"][0]
        cases[comp["name"]] = comp["polymer"]["repeat_units"]["A"]
    if args.cases:
        cases = json.loads(args.cases.read_text())
        if not isinstance(cases, dict) or not cases:
            raise ValueError("Expected named PSMILES cases")
        if any(
            Path(k).name != k or k in ("", ".", "..") or not isinstance(v, str)
            for k, v in cases.items()
        ):
            raise ValueError("Invalid panel identifier or PSMILES")
    for name, repeat in cases.items():
        for family in ("pcff", "opls/2024/opls-aa"):
            work = out / name / family
            row = {
                "id": name,
                "psmiles": repeat,
                "field": family,
                "dp": 4,
                "nchains": 2,
                "density": 0.5,
                "seed": 2026,
                "field_sha256": _field_sources(family, root, None)[3],
            }
            try:
                data = builder.build_cell(
                    repeat, work, field=family, dp=4, nchains=2, density=0.5, seed=2026
                )
            except RuntimeError as exc:
                row.update(built=False, diagnostic=str(exc))
            else:
                row.update(
                    built=True, data_sha256=sha256(data.read_bytes()).hexdigest()
                )
            rows.append(row)
    (out / "reference.json").write_text(
        json.dumps(
            {"builder_sha256": sha256(source.read_bytes()).hexdigest(), "rows": rows},
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
