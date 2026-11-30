import argparse
parser = argparse.ArgumentParser(description="Reproduce the post-J115 OPLS research diagnostics from the repository root.")
parser.add_argument("--out", required=True)
args = parser.parse_args()
import gzip,json,collections
from pathlib import Path
from rdkit import Chem,rdBase
from island.forcefields.assignment_core import PolymerSpec,normalize
from island.forcefields.assignment_core.topology import molecule
p=Path('docs/evidence/phase_4j115/results.jsonl.gz')
with gzip.open(p,'rt') as f:rows=[r for r in map(json.loads,f) if r['panel']=='fixed982' and r['field']=='opls']
patterns={'imide':'[#7]([#6](=[#8]))[#6](=[#8])','amide_or_related':'[#7][#6]=[#8]','urea':'[#7][#6](=[#8])[#7]','carbamate':'[#7][#6](=[#8])[#8]','aryl_br':'[c][Br]','aryl_i':'[c][I]','nitrile':'[#6]#[#7]','sulfone':'[#16X4](=[#8])(=[#8])','phosphorus':'[#15]','fluorine':'[#9]'}
queries={k:Chem.MolFromSmarts(v) for k,v in patterns.items()}
records=[];errs=[];localized=collections.defaultdict(set);terms=collections.defaultdict(set)
for r in rows:
 try:
  graph=normalize(PolymerSpec((('A',r['psmiles']),),r['dp'],end_groups=tuple(r['end_groups'])))
  mol=molecule(graph)
 except Exception as e:
  errs.append({'id':r['id'],'error':str(e)});mol=Chem.MolFromSmiles(r['psmiles'])
 labels={k for k,q in queries.items() if mol.HasSubstructMatch(q)}
 if any(a.GetIsAromatic() and a.GetAtomicNum()!=6 for a in mol.GetAtoms()):labels.add('heteroaromatic')
 ns={m[0] for m in mol.GetSubstructMatches(queries['imide'])}
 for idx in ns:
  n=mol.GetAtomWithIdx(idx)
  if n.GetTotalNumHs(includeNeighbors=True):labels.add('NH_imide')
  else:labels.add('N_substituted_imide')
  if any(a.GetIsAromatic() and a.GetAtomicNum()==6 and not any(b.GetBondType()==Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetAtomicNum()==8 for b in a.GetBonds()) for a in n.GetNeighbors()):labels.add('N_aryl_imide')
 if 'heteroaromatic' in labels and 'imide' not in labels:labels.add('heteroaromatic_without_imide')
 d=r.get('failure',{});rec={'id':r['id'],'psmiles':r['psmiles'],'assigned':r['assigned'],'labels':sorted(labels),'categories':d.get('categories',[])};records.append(rec)
summary={}
for k in sorted({x for r in records for x in r['labels']}):
 selected=[r for r in records if k in r['labels']];bad=[r for r in selected if not r['assigned']]
 summary[k]={'inputs':len(selected),'assigned':sum(r['assigned'] for r in selected),'failed':len(bad),'failure_categories':dict(collections.Counter(c for r in bad for c in r['categories'])),'examples':[r['id'] for r in bad[:6]]}
result={'rdkit_version':rdBase.rdkitVersion,'source_results':str(p),'scope':'Overlapping complete-graph motifs; repeat-unit fallback only for graph normalization failures. Correlation, not causal or additive gains.','smarts':patterns,'summary':summary,'normalization_failures':errs,'records':records}
Path(args.out).write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(summary,indent=2));print('normalization_errors',len(errs))
