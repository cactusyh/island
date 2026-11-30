# Post-J115 OPLS research evidence

These diagnostics support [the research report](../../opls_coverage_roadmap_after_j115.md). They do not introduce a force-field profile or change the J115 benchmark results.

- `motif-audit.json.gz`: overlapping structural labels on all 982 complete DP4 graphs reconstructed from the archived benchmark. All normalization operations succeeded. Counts describe co-occurrence, not the cause of every failure or a forecast of gains.
- `probes.json.gz`: 17 new small-molecule assignment probes, including full failure diagnostics and field hashes for successful cases.
- `cap-probes.json.gz`: 9 new assignments for three benchmark inputs under three end-group choices. Changing end groups changes chemistry; successes are not gains on the fixed H-capped panel.
- `research-sources.json`: URL, retrieval timestamp, SHA256, and review depth for newly reviewed sources. Earlier literature evidence remains in `../phase_4j114/research-sources.json`.
- `*.body.gz`: exact compressed responses for the four newly reviewed sources. Their uncompressed hashes match `research-sources.json`.
- `manifest.json`: code baseline, archived benchmark hash, fixed raw source hash, and hashes of this evidence bundle's files.

The existing J115 `results.jsonl.gz` is reused, not rerun. New probes used RDKit 2024.09.6, EMC 9.4.4 (Oct 7 2026 build), and installed `opls-polymer-v6`. Small-molecule backend timeout was 10 seconds; end-group probes used 15 seconds. Assignment default seed was 2026. Native failures may mask later missing terms. These probes check assignment, not physical accuracy.

Run the following from the repository root with RDKit and the project's pinned EMC installation available. Use an empty work directory and install the same v6 profile; the output field hashes can be compared against the archived successful probes.

```bash
mkdir -p work/opls-roadmap
PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  opls-polymer-v6 work/opls-roadmap/v6
PYTHONPATH=.:src python docs/evidence/opls_roadmap_j115/audit.py \
  --out work/opls-roadmap/motif-audit.json
PYTHONPATH=.:src python docs/evidence/opls_roadmap_j115/probes.py \
  --field work/opls-roadmap/v6 --out work/opls-roadmap/probes.json
PYTHONPATH=.:src python docs/evidence/opls_roadmap_j115/cap_probes.py \
  --field work/opls-roadmap/v6 --out work/opls-roadmap/cap-probes.json
```

The scripts preserve the experiments' original algorithms; only field and output paths were made configurable. Compare counts, assignment outcomes, parameter tuples and field hashes, rather than timestamps, timing measurements or backend temporary-directory text. The audit has a repeat-unit fallback for normalization errors, but it was never used in the archived run; if errors occur in a rerun, do not describe that rerun as entirely complete-graph statistics.

Verify the archived files with standard Python:

```bash
python - <<'PY'
import gzip, hashlib, json
from pathlib import Path
p = Path('docs/evidence/opls_roadmap_j115')
m = json.loads((p / 'manifest.json').read_text())
for name, expected in m['files'].items():
    assert hashlib.sha256((p / name).read_bytes()).hexdigest() == expected, name
baseline = Path('docs/evidence/phase_4j115/results.jsonl.gz')
assert hashlib.sha256(baseline.read_bytes()).hexdigest() == m['baseline_results_sha256']
for source in json.loads((p / 'research-sources.json').read_text())['new_sources']:
    raw = gzip.decompress((p / (source['name'] + '.body.gz')).read_bytes())
    assert hashlib.sha256(raw).hexdigest() == source['sha256']
audit = json.loads(gzip.decompress((p / 'motif-audit.json.gz').read_bytes()))
assert len(audit['records']) == 982
assert sum(r['assigned'] for r in audit['records']) == 472
assert not audit['normalization_failures']
assert len(json.loads(gzip.decompress((p / 'probes.json.gz').read_bytes()))) == 17
assert len(json.loads(gzip.decompress((p / 'cap-probes.json.gz').read_bytes()))) == 9
print('Evidence hashes and counts verified.')
PY
```
