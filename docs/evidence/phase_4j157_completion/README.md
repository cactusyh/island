J157 completion evidence

This directory qualifies the isolated source exported from commit
`d1d869a7d1b374cd1ae3e571b15e3884294b4073`. The source manifest was written before
execution. Every geometry/native/extended campaign records its actual interpreter,
package versions, argv, environment and source inventory in `provenance.json`,
then verifies that inventory again after execution. No shared-checkout source
edits were used for these final campaigns.

`results.json`: 36/36 geometry, 14/16 native MD and 2/2 separately selected
opls-polymer-v3 MD cases. Geometry contains exactly six kinds × three DPs × two
seeds. Native failures remain in the denominator. `validation.json` separates
276 integration tests from the 134 installed-wheel chemistry tests in each of two
RDKit environments. Geometry uses RDKit 2026.3.6; native MD uses 2024.9.6.

`frozen-source.tar.gz` contains the exported code, drivers, tests, examples and
small archived input/summary resources needed by these tests. The manifest covers
1,499 files. Five historical notebook backups are in the source export but not
in the wheel; `wheel-verification.json` verifies all 456 actual package files.
The wheel can be rebuilt from this source and pyproject.toml. Engine executables
and complete third-party force-field distributions are not redistributed.

The three raw archives retain recipes, coordinates, conformations, MD inputs,
logs, checkpoints, trajectories, restarts and failures. Before archival the
summary was compared to the 36 raw geometry records and coordinate hashes; 1,032
successful-MD checkpoint members were verified. `archive-manifest.json` binds
all four containers and all 2,970 members. `receipt.json` binds the top-level
records and containers. Verify from a checkout with NumPy installed:

```bash
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j157_completion
```

The exact commands and environment-specific paths are in `commands.txt` and the
per-campaign provenance records. To regenerate in another environment, unpack
`frozen-source.tar.gz` into a new directory, set PYTHONPATH to its src and root,
then run `scripts/validate_j157.py` with fresh output directories and explicit
local LAMMPS/PACKMOL paths. Preserve the interpreter/library versions if comparing
coordinates. Native MD intentionally exits nonzero for the two stock OPLS gaps.

`sanitization-panel-driver.txt` is executable Python and preserves the additional
982-graph chemical-equivalence audit verbatim; its absolute paths identify this
run. `sanitization-panel.json` retains every input/result. This audit forces the
optimized sanitizer on the fixed H-capped DP4 panel and compares atom-indexed
chemistry, rings and stereochemistry against ordinary RDKit sanitization. It is
not a new force-field coverage or property benchmark.

`development-clean-install-failure.log` records the pre-fix optional SciPy import
failure. Initial-venv files describe creation of that clean environment; final
clean-wheel logs, XML and environment records describe the corrected installed
wheel, with no SciPy in either RDKit environment. These development failures are
not included in final pass counts. GitHub Actions is configured but was not run
remotely in this session.

All qualification concerns initial geometry and software workflows. Native MD is
60 × 0.1 fs on short chains. Dense long-chain packing, ring threading, equilibrium
sampling and physical accuracy are unmeasured. Geometry replay regenerates local
templates on the same normalized graph; independent-process full rebuilding is
covered separately by the small mixed-repeat stereo example.
