# J154A evidence

The original working outputs are under `/tmp/island-j154a`. The reproducibility subset is archived here; complete external parameter libraries, restart files and trajectory sequences are excluded.

Key outputs used for the report:

- `results.json.gz`: `targets` contains 35 small/original-H/separate-methyl records (16 pass); `boundaries` contains 17 DP/one-end/block/branch controls (9 pass). Passing means complete assignment, finite forces and 25 fs NVT; no equilibrium/property validation is implied.
- `panel.json`, `boundary-panel.json`: exact input specifications, never modified to replace an original failure with a different cap.
- `source-checks.json.gz`: three source-residue numerical checks, eight acid typing traces, pinned hashes and selected source rows.
- `native-checks.tar.gz`: model data/parameters, input scripts, numerical and MD logs, final frames. No full field installation or trajectory sequence.
- `native-typing.tar.gz`: native acid typing logs and replay inputs.
- `cap-comparison.json`: original failure and separately specified alternative successes. This preflight report does not assess MD.
- `exploratory-failure.log`, `exploratory-program.py.txt`: earlier pre-embedding-path interruption, separate from the final campaign denominator.
- `regression.log`, `ruff.log`, `verification.json`: tests and verification metadata.
- `sha256.json`: hashes of every other evidence file and every archive member.

Use the commands in [the stage report](../../phase_4j154a.md) to reproduce the campaigns with the pinned field installation. The parameter tables were unchanged; no original-benchmark coverage gain is claimed.
