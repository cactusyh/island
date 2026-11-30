"""Verify J124 evidence hashes; this does not repeat assignment or simulation."""

import json
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
manifest = json.loads((root / "manifest.json").read_text())
for name, expected in manifest["files"].items():
    if sha256((root / name).read_bytes()).hexdigest() != expected:
        raise ValueError(f"Evidence hash mismatch: {name}")
print(f"Verified {len(manifest['files'])} J124 evidence files.")
