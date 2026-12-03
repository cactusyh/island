import gzip,json,tarfile,hashlib
from pathlib import Path
from island.benchmarks.report import summarize
root=Path('docs/evidence/phase_4j156')
receipt=json.loads((root/'receipt.json').read_text())
for name,expected in receipt['files_sha256'].items():
 with (root/name).open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==expected,name
inventories=json.load(gzip.open(root/'archive-members.json.gz','rt'));count=0
for name,expected in inventories.items():
 seen=set()
 with tarfile.open(root/name,'r:gz') as bundle:
  for member in bundle:
   assert member.isfile() and member.name not in seen
   with bundle.extractfile(member) as stream: actual=hashlib.file_digest(stream,'sha256').hexdigest()
   assert member.size==expected[member.name]['bytes'] and actual==expected[member.name]['sha256'],member.name
   seen.add(member.name);count+=1
 assert seen==set(expected)
m=json.load(gzip.open(root/'manifest.json.gz','rt'));rows=[json.loads(l) for l in gzip.open(root/'results.jsonl.gz','rt')];s=summarize(m,rows);original=json.load(gzip.open(root/'summary.json.gz','rt'))
# Summation order can change only float roundoff; all discrete verdicts must agree.
for name,g in s['groups'].items():
 for key,value in g.items():
  if not key.endswith('seconds'):assert value==original['groups'][name][key],(name,key)
assert s['missing_terms']==original['missing_terms']
assert s['recorded_jobs']==7330
record={'archive_members_verified':count,'all_receipt_hashes_verified':True,'archived_summary_reproduced':True,'jobs':7330}
(root/'verification.json').write_text(json.dumps(record,indent=2)+'\n');print(record)
