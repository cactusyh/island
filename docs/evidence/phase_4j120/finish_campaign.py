"""Finish an already running campaign without modifying Git reports or thresholds."""
import hashlib,json,os,shutil,subprocess,sys,tarfile,time
from pathlib import Path
work=Path('/tmp/island-j120');campaign=work/'campaign'
repo=Path('/inspire/ssd/project/sais-suiren-foundation-model-prediction/public/yh/island')
destination=repo.parent/'island-j120-results'
manifest=work/'frozen-campaign-manifest.json'
reference=work/'frozen-reference.pdf'
source=work/'native-smoke-release/source'
while not (campaign/'runs.json').exists():
 time.sleep(30)
env={**os.environ,'PYTHONPATH':str(source)+os.pathsep+os.environ.get('PYTHONPATH','')}
with (work/'final-analysis.log').open('w') as log:
 result=subprocess.run([sys.executable,'-m','island.workflows.property_campaign','analyze',str(manifest),str(campaign),'--reference-file',str(reference)],cwd=source,env=env,stdout=log,stderr=subprocess.STDOUT,check=False)
if result.returncode:
 raise RuntimeError('Final campaign analysis failed; original runs retained')
destination.mkdir(exist_ok=False)
for src,name in [(manifest,'campaign.json'),(reference,'reference.pdf'),(campaign/'analysis.json','analysis.json'),(campaign/'runs.json','runs.json'),(Path(__file__),'finish_campaign.py')]:shutil.copyfile(src,destination/name)
with tarfile.open(destination/'complete-raw-campaign.tar.gz','w:gz',compresslevel=2) as archive:
 archive.add(campaign,arcname='campaign')
 archive.add(source,arcname='analysis-source')
def sha(path):
 with path.open('rb') as handle:return hashlib.file_digest(handle,'sha256').hexdigest()
receipt={'files_sha256':{p.name:sha(p) for p in destination.iterdir() if p.is_file()},'physical_validation':False,'analysis_source':'Frozen J120 native-smoke-release source snapshot','git_reports_updated':False,'note':'Inspect individual convergence and property gates. Artifact completion is not force-field validation.'}
(destination/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps({'result_directory':str(destination),'status':json.loads((destination/'analysis.json').read_text())['status']},indent=2),flush=True)
