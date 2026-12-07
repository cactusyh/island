"""Fork audited finite packing into a new MD protocol without repacking."""

import fcntl
import json
import shutil
from pathlib import Path

import numpy as np

from .recipe import checkpoint, digest, write_json
from .recipe_config import PolymerRecipe


def reuse_packing(source, destination, recipe):
    """Copy verified packing into a fresh run; only MD policies may differ.

    The source run is locked and remains unchanged. The new packing checkpoint
    includes the original recipe, original checkpoint and a fresh geometry audit.
    Model, composition, seed, conformation and packing settings must match.
    """
    from rdkit import Chem

    from island.conformations.periodic_geometry import audit_periodic_geometry

    source, destination = Path(source).resolve(), Path(destination).resolve()
    cfg = PolymerRecipe.from_dict(
        recipe.payload() if isinstance(recipe, PolymerRecipe) else recipe
    )
    if cfg.architecture == "crosslinked" or cfg.packing is None:
        raise ValueError("Packing reuse requires an audited finite recipe")
    with (source / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        original = json.loads((source / "recipe.json").read_text())
        old = PolymerRecipe.from_dict(original).payload()
        new = cfg.payload()
        mutable = {"md", "compression", "equilibration"}
        if {k: v for k, v in old.items() if k not in mutable} != {
            k: v for k, v in new.items() if k not in mutable
        }:
            raise ValueError(
                "Packing reuse may change only MD/compression/equilibration"
            )
        packed = source / "packing"
        files = json.loads((packed / "checkpoint.json").read_text())
        required = {
            "molecule.json",
            "coordinates.npz",
            "site-map.json",
            "periodic-geometry.json",
        }
        if not required <= files.keys():
            raise ValueError("Packing checkpoint lacks audited structure files")
        for name, expected in files.items():
            path = packed / name
            if path.is_symlink() or not path.resolve().is_relative_to(packed):
                raise ValueError("Invalid packing checkpoint path")
            if digest(path) != expected:
                raise ValueError(f"Packing checkpoint changed: {name}")
        if (
            json.loads((packed / "periodic-geometry.json").read_text())["status"]
            != "passed"
        ):
            raise ValueError("Source packing did not pass geometry audit")
        (mol,) = Chem.JSONToMols((packed / "molecule.json").read_text())
        with np.load(packed / "coordinates.npz") as arrays:
            audit = audit_periodic_geometry(
                mol,
                arrays["xyz"],
                arrays["box"],
                site_map=json.loads((packed / "site-map.json").read_text()),
                expected_density=cfg.density_g_cm3,
                vdw_scale=cfg.packing.vdw_scale,
                max_reported_contacts=cfg.packing.max_reported_contacts,
            )
        if audit["status"] != "passed":
            raise ValueError("Reused packing failed fresh geometry audit")
        destination.mkdir(parents=True, exist_ok=False)
        with (destination / ".lock").open("a") as target_lock:
            fcntl.flock(target_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            write_json(destination / "recipe.json", new)
            with checkpoint(destination, "packing") as (work, _):
                for name in files:
                    target = work / name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(packed / name, target)
                    if digest(target) != files[name]:
                        raise ValueError("Packing changed during copy")
                # Retain prior imports when forking an already reused run.
                history = work / "reuse"
                index = 1
                while (history / str(index)).exists():
                    index += 1
                history = history / str(index)
                history.mkdir(parents=True)
                shutil.copyfile(source / "recipe.json", history / "source-recipe.json")
                shutil.copyfile(
                    packed / "checkpoint.json", history / "source-checkpoint.json"
                )
                write_json(history / "audit.json", audit)
                write_json(
                    history / "provenance.json",
                    {
                        "source": str(source),
                        "source_recipe_sha256": digest(history / "source-recipe.json"),
                        "source_checkpoint_sha256": digest(
                            history / "source-checkpoint.json"
                        ),
                        "target_recipe_sha256": digest(destination / "recipe.json"),
                        "copied_files": files,
                    },
                )
    return audit
