"""Compare explicitly requested terminal chemistries without changing a recipe.

Every variant is a distinct finite chemical system. Assignment successes in
alternatives never replace the original result or establish MD readiness.
"""

import argparse
import json
import re
from copy import deepcopy
from pathlib import Path

from .recipe_config import PolymerRecipe
from .recipe_preflight import preflight_recipe


def compare_end_groups(recipe, variants, directory, *, backend_timeout=30):
    """Preflight the original and user-declared cap pairs on a finite polymer.

    ``variants`` maps path-safe names to [head, tail] pairs. None means H,
    exactly as in PolymerSpec. No cap suggestions or selection are automated.
    Mixtures and reaction networks must be examined as their actual inputs.
    """
    original = deepcopy(
        recipe.payload() if isinstance(recipe, PolymerRecipe) else recipe
    )
    cfg = PolymerRecipe.from_dict(original)
    if cfg.forcefield.field_dir:
        original["forcefield"]["field_dir"] = str(
            Path(cfg.forcefield.field_dir).resolve()
        )
    if cfg.architecture not in ("homopolymer", "block", "copolymer", "branched") or (
        cfg.components is not None
    ):
        raise ValueError("Cap comparison requires one finite polymer recipe")
    spec = cfg.polymer_spec()
    if spec.crosslinks:
        raise ValueError(
            "Explicit crosslink site IDs require a separately authored recipe"
        )
    if spec.branches:
        from island.forcefields.assignment_core import normalize
        from island.forcefields.polymer_context import polymer_context

        roles = {
            row["site_id"]: row["roles"]
            for row in polymer_context(normalize(spec))["sites"]
        }
        if any("repeat" not in roles[b.anchor_site] for b in spec.branches):
            raise ValueError("Cap comparison requires branch anchors on repeat atoms")
    if not isinstance(variants, dict) or not variants:
        raise ValueError("Declare at least one explicit end-group variant")
    jobs = {"original": original}
    for name, caps in variants.items():
        if (
            not isinstance(name, str)
            or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", name)
            or name == "original"
        ):
            raise ValueError("Variant names must be path-safe and not 'original'")
        if not isinstance(caps, (list, tuple)) or len(caps) != 2:
            raise ValueError("Each variant requires [head, tail] end groups")
        candidate = deepcopy(original)
        candidate["polymer"]["end_groups"] = list(caps)
        PolymerRecipe.from_dict(candidate).polymer_spec()
        jobs[name] = candidate
    out = Path(directory).resolve()
    out.mkdir(parents=True, exist_ok=False)
    result = {
        "schema": 1,
        "scope": "distinct_terminal_chemistries",
        "original_replaced": False,
        "coverage_gain": "not_assessed",
        "md": "unmeasured",
        "physical_validation": "unmeasured",
        "records": [],
    }
    for name, candidate in jobs.items():
        check = preflight_recipe(candidate, out / name, backend_timeout=backend_timeout)
        result["records"].append(
            {"variant": name, "original_input": name == "original", "report": check}
        )
        (out / "comparison.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recipe", type=Path)
    parser.add_argument(
        "variants", type=Path, help="JSON object of named [head, tail] pairs"
    )
    parser.add_argument("directory", type=Path)
    parser.add_argument("--backend-timeout", type=float, default=30)
    args = parser.parse_args()
    payload = json.loads(args.recipe.read_text())
    field_dir = payload.get("forcefield", {}).get("field_dir")
    if field_dir:
        payload["forcefield"]["field_dir"] = str(
            (args.recipe.resolve().parent / field_dir).resolve()
        )
    result = compare_end_groups(
        payload,
        json.loads(args.variants.read_text()),
        args.directory,
        backend_timeout=args.backend_timeout,
    )
    print(
        json.dumps(
            {
                "comparison": str(args.directory.resolve() / "comparison.json"),
                "assigned": {
                    r["variant"]: r["report"]["all_checked_graphs_assigned"]
                    for r in result["records"]
                },
                "coverage_gain": result["coverage_gain"],
                "md": result["md"],
            },
            indent=2,
        )
    )
    # The requested original remains the exit-status criterion, even when an
    # alternative can be assigned. The full comparison is always retained.
    if not result["records"][0]["report"]["all_checked_graphs_assigned"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
