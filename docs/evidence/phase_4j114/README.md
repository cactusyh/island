# J114 evidence

Implementation: `c4ce22b` on `codex/j114-opls-source-expansion`.

- `results.jsonl.gz`, `summary.json`, `inputs.json`, `coverage.tar.gz`: all 982 fixed DP4 H-capped inputs and 34 challenges, OPLS complete-graph entry. Every failure stays in the denominator. These measure assignment, not MD or property accuracy.
- `controls.json`, `profile-controls.tar.gz`: same-code v4 controls for every observed assignment-status or successful type-count change against J113.
- `profile.json`: pinned base and installed assets, quoted BOSS atom rows and charge derivations. The nitrile extension changes charges/LJ, not native bonded coefficients.
- `native-checks.json`, `native-validation.tar.gz`: four force-gradient/permutation models and four 150-fs periodic recipes, with generated coefficients, structures, trajectories and identical resume results. Equilibration remains `unmeasured`.
- `research-sources.json`: primary URLs, retrieval timestamps, response hashes and explicit evidence levels. The latest PolyJarvis inspected is v3 / tag acsami-r2, not v1.
- `polyjarvis-survey-audit.json`: independently counted published probe records; the OPLS subset is selection-biased and cannot be a whole-panel OPLS coverage rate.
- `regression-125.log`: 109 J107B/J111/J112/J113 tests and the initial 16 J114 tests passed together.
- `j114-25.log`: all final 25 J114 tests passed, including nine added non-nitrile charge/coefficient comparisons. These overlap the earlier 16; there are 134 distinct passing tests across the two successful runs, not 150.
- `regression-path-metadata-failure.log.gz`: intermediate added tests compared complete parameter text including the different v4/v5 directory path. All nine failed only on that metadata. The final tests normalize that exact directory path and still compare all exported coefficients/settings and atom charges.
- `exploratory-nitrile-probes.json`: original v4/candidate small-molecule probes, including retained unsupported aromatic and adjacent-dinitrile cases. The candidate was exploratory; final installed hashes are in `profile.json`.
- `environment.json`: binary/script hashes and distinct native/test RDKit environments.

Archives omit complete third-party force-field assets. Reproduction requires the pinned EMC distribution. `manifest.json` binds each retained file and archive member to SHA256 and the committed implementation files. Bibliographic discovery or a successful short simulation does not constitute independent force-field accuracy validation.

Verify locally with `python docs/evidence/phase_4j114/verify.py`.
