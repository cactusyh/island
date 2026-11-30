import argparse
parser = argparse.ArgumentParser(description="Reproduce the post-J115 OPLS research diagnostics from the repository root.")
parser.add_argument("--out", required=True)
parser.add_argument("--field", required=True, help="Installed opls-polymer-v6 directory")
args = parser.parse_args()
import gzip,json
from pathlib import Path
from rdkit import Chem
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_diagnostics import assignment_failure
from island.forcefields.assignment_core import PolymerSpec,normalize
from island.forcefields.assignment_core.topology import molecule
with gzip.open('docs/evidence/phase_4j115/results.jsonl.gz','rt') as f:
    cases=[r for r in map(json.loads,f) if r['panel']=='fixed982' and r['id'] in ['PI656','PI657','PI658']]
rows=[]
for r in cases:
    for caps in [(None,None),('*C',None),('*C','*C')]:
        mol=molecule(normalize(PolymerSpec((('A',r['psmiles']),),4,end_groups=caps)))
        row={'id':r['id'],'psmiles':r['psmiles'],'dp':4,'end_groups':caps,'complete_smiles':Chem.MolToSmiles(mol)}
        try:
            a=assign_polymer_parameters(mol,'opls',field_dir=Path(args.field),backend_timeout=15)
            row.update(assigned=True,field_sha256=a.field_sha256)
        except Exception as e:
            row.update(assigned=False,failure=assignment_failure(e))
        rows.append(row)
        print(row['id'],caps,row['assigned'],row.get('failure',{}).get('categories'),row.get('failure',{}).get('parameter_tuples'),flush=True)
        Path(args.out).write_text(json.dumps(rows,indent=2)+'\n')
