import argparse
parser = argparse.ArgumentParser(description="Reproduce the post-J115 OPLS research diagnostics from the repository root.")
parser.add_argument("--out", required=True)
parser.add_argument("--field", required=True, help="Installed opls-polymer-v6 directory")
args = parser.parse_args()
from pathlib import Path
import json
from rdkit import Chem
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_diagnostics import assignment_failure
cases={'acyclic_NH_imide':'CC(=O)NC(C)=O','acyclic_NMe_imide':'CC(=O)N(C)C(C)=O','succinimide':'O=C1CCC(=O)N1','NMe_succinimide':'CN1C(=O)CCC1=O','NPh_succinimide':'O=C1CCC(=O)N1c1ccccc1','phthalimide':'O=C1NC(=O)c2ccccc12','NMe_phthalimide':'CN1C(=O)c2ccccc2C1=O','NPh_phthalimide':'O=C1N(c2ccccc2)C(=O)c2ccccc21','urea':'NC(=O)N','dimethylurea':'CNC(=O)NC','tetramethylurea':'CN(C)C(=O)N(C)C','benzamide':'NC(=O)c1ccccc1','NMe_benzamide':'CNC(=O)c1ccccc1','bromobenzene':'Brc1ccccc1','pyridine':'c1ccncc1','thiophene':'c1ccsc1','trifluoroanisole':'FC(F)(F)Oc1ccccc1'}
rows=[]
for name,smi in cases.items():
 r={'name':name,'smiles':smi}
 try:
  a=assign_polymer_parameters(Chem.MolFromSmiles(smi),'opls',field_dir=Path(args.field),backend_timeout=10);r.update(assigned=True,field_sha256=a.field_sha256)
 except Exception as e:r.update(assigned=False,failure=assignment_failure(e))
 rows.append(r);print(name,r['assigned'],r.get('failure',{}).get('categories'),flush=True)
 Path(args.out).write_text(json.dumps(rows,indent=2)+'\n')
