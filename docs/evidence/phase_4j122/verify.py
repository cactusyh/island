"""Verify archived J122 evidence; does not run simulations."""

import json
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
manifest = json.loads((root / "manifest.json").read_text())
for name, expected in manifest["files"].items():
    assert sha256((root / name).read_bytes()).hexdigest() == expected, name
print(f"Verified {len(manifest['files'])} J122 evidence files.")
