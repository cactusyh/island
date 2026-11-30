import json,os,sys,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path('/tmp/island-j120/campaign');root.mkdir(exist_ok=True)
jobs=[]
for size in (64,128):
 for seed in (173,997,2026):
  name=f'hexane-{size}-{seed}'
  recipe={'schema':2,'components':[{'name':'hexane','count':size,'smiles':'CCCCCC'}],'forcefield':{'name':'opls','profile':'opls-polymer-v8'},'density_g_cm3':0.6,'seed':seed,'md':{'temperature_k':293.15,'pressure_atm':1.0,'timestep_fs':0.5,'nvt_steps':10000,'npt_steps':40000,'production_steps':80000,'sample_every':50,'segment_steps':80000},'equilibration':{'max_segments':6,'steps_per_segment':80000,'consecutive_passes':2,'production_on_exhaustion':False}}
  path=root/(name+'.json');path.write_text(json.dumps(recipe,indent=2)+'\n');jobs.append((name,path))
(root/'campaign.json').write_text(json.dumps({'purpose':'OPLS liquid hexane density; statistical stationarity does not validate polymers','sizes':[64,128],'seeds':[173,997,2026],'temperature_K':293.15,'pressure_atm':1.0,'cases':[n for n,p in jobs]},indent=2)+'\n')
def run(job):
 name,p=job
 with (root/(name+'.log')).open('w')as log:
  proc=subprocess.run([sys.executable,'-m','island.workflows.recipe',str(p),str(root/name),'--lammps',os.environ['ISLAND_ASSIGNMENT_LAMMPS'],'--packmol',os.environ['ISLAND_PACKMOL']],stdout=log,stderr=subprocess.STDOUT,check=False)
 print(name,proc.returncode,flush=True)
 return {'name':name,'exit_code':proc.returncode}
with ThreadPoolExecutor(3)as ex:rows=list(ex.map(run,jobs))
(root/'runs.json').write_text(json.dumps(rows,indent=2)+'\n')
