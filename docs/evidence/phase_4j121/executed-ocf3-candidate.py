from pathlib import Path
import shutil,json,hashlib
from rdkit import Chem
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_diagnostics import assignment_failure
src=Path('/tmp/island-j121/v8');out=Path('/tmp/island-j121/ocf3-candidate')
shutil.copytree(src,out)
p=out/'opls/2024/opls-aa.top';t=p.read_text().replace('(?','(?\n (o2tf)\n (c4tf)\n (f1tf)',1)
rows='9000\to2tf\tO\t-\t-\t0\tO(^6c)(C(F)(F)(F))\n9001\tc4tf\tC\t-\t-\t0\tC(O(^6c))(F)(F)(F)\n9002\tf1tf\tF\t-\t-\t0\tF(C(O(^6c))(F)(F))\n'
p.write_text(t.replace('ITEM\tEND\t# RULES',rows+'ITEM\tEND\t# RULES'))
p=out/'opls/2024/opls-aa.prm';t=p.read_text()
adds={'MASS':'o2tf\t15.9994\tO\t2\t0\t984\tOCF3 oxygen\nc4tf\t12.011\tC\t4\t0\t985\tOCF3 carbon\nf1tf\t18.998\tF\t1\t0\t986\tOCF3 fluorine\n',
'EQUIVALENCE':'o2tf\to2tf\to2tf\to2\to2\to2\to2\nc4tf\tc4tf\tc4tf\tc4\tc4\tc4\tc4\nf1tf\tf1tf\tf1tf\tf1\tf1\tf1\tf1\n',
'NONBOND':'o2tf\to2tf\t2.9\t0.14\nc4tf\tc4tf\t3.5\t0.066\nf1tf\tf1tf\t2.9\t0.06\n',
'INCREMENT':'c3a\to2tf\t0.1\t-0.1\no2tf\tc4tf\t-0.15\t0.15\nc4tf\tf1tf\t0.15\t-0.15\n'}
for k,v in adds.items():t=t.replace('ITEM\tEND\t# '+k+'\n',v+'ITEM\tEND\t# '+k+'\n')
p.write_text(t)
# This is an incomplete research candidate, not an installed release profile.
(out/'profile.json').unlink()
result={'scope':'Unreleased charge/LJ closure probe; no missing bonded parameters filled','smiles':'FC(F)(F)Oc1ccccc1','atom_source_ids':[983,984,985,986],'modifications':adds}
try:
 a=assign_polymer_parameters(Chem.MolFromSmiles(result['smiles']),'opls',field_dir=out,backend_timeout=15);result['assigned']=True
except Exception as e:result.update(assigned=False,failure=assignment_failure(e))
result['candidate_files']={str(p.relative_to(out)):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()}
Path('/tmp/island-j121/ocf3-candidate-result.json').write_text(json.dumps(result,indent=2)+'\n')
print(result.get('failure',{}).get('parameter_tuples'));print(result['assigned'])
