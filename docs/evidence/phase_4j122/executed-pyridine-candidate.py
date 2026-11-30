from pathlib import Path
import shutil,json
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_diagnostics import assignment_failure
from rdkit import Chem
src=Path('/tmp/island-j121/v8');out=Path('/tmp/island-j122/pyridine-trial')
shutil.copytree(src,out,dirs_exist_ok=True)
# Ring ordering: N, ortho, meta, para, meta, ortho.
kind=['n2py','c3py1','c3py2','c3py3','c3py2','c3py1']
rows=[]
def center(i, external, tails=True):
 def arm(indices):
  result=''
  for j in reversed(indices):
   symbol='n' if j==0 else 'c'
   nxt=(j+(1 if indices[0]==(i+1)%6 else -1))%6
   continuation=f'({result})' if result else f'(^6:{"n" if nxt==0 else "c"})'
   result=f'^6:{symbol}'+(f'({external[j]})' if j else '')+continuation
  return result
 return f'^6{"n" if i==0 else "c"}({arm([(i-1)%6,(i-2)%6])})({arm([(i+1)%6,(i+2)%6,(i+3)%6])})'+(f'({external[i]})' if i and tails else '')
for alpha in [None,'C(H)(H)(H)','C(C(~*)(~*)(~*))(H)(H)']:
 external=['','H','H','H','H','H']
 if alpha:external[1]=alpha
 for i in range(6):
  rows.append((kind[i],'N' if i==0 else 'C',center(i,external)))
  if i and external[i]=='H': rows.append(('h1py'+kind[i][-1],'H','H('+center(i,external,False)+')'))
 if alpha:
  tails='(H)(H)(H)' if 'C(C' not in alpha else '(C(~*)(~*)(~*))(H)(H)'
  rows.append(('c4py','C','C('+center(1,external,False)+')'+tails))
  htails=tails.rsplit('(H)',1)[0]
  rows.append(('h1','H','H(C('+center(1,external,False)+')'+htails+')'))
p=out/'opls/2024/opls-aa.top';text=p.read_text().replace('(?','(?'+''.join('\n ('+k+')' for k in ['n2py','c3py1','c3py2','c3py3','h1py1','h1py2','h1py3','c4py']),1)
text=text.replace('ITEM\tEND\t# RULES',''.join(f'{9000+i}\t{k}\t{e}\t-\t-\t0\t{s}\n' for i,(k,e,s) in enumerate(rows))+'ITEM\tEND\t# RULES');p.write_text(text)
p=out/'opls/2024/opls-aa.prm';text=p.read_text().replace('FFDEPTH\t\t6\n','FFDEPTH\t\t8\n')
adds={k:'' for k in ['MASS','EQUIVALENCE','NONBOND','INCREMENT']}
for k,el,m,v,ref,alias,sigma,eps in [('n2py','N',14.0067,2,520,'n2a6',3.25,.17),('c3py1','C',12.011,3,521,'c3a',3.55,.07),('c3py2','C',12.011,3,522,'c3a',3.55,.07),('c3py3','C',12.011,3,523,'c3a',3.55,.07),('h1py1','H',1.0079,1,524,'h1a',2.42,.03),('h1py2','H',1.0079,1,525,'h1a',2.42,.03),('h1py3','H',1.0079,1,526,'h1a',2.42,.03),('c4py','C',12.011,4,670,'c4',3.5,.066)]:
 adds['MASS']+=f'{k}\t{m}\t{el}\t{v}\t0\t{ref}\tpyridine prototype\n';adds['EQUIVALENCE']+='\t'.join([k,k,k,alias,alias,alias,alias])+'\n';adds['NONBOND']+=f'{k}\t{k}\t{sigma}\t{eps}\n'
for a,b,q in [('n2py','c3py1',-.339),('c3py1','c3py2',.146),('c3py2','c3py3',-.146),('c3py1','h1py1',-.012),('c3py2','h1py2',-.155),('c3py3','h1py3',-.065),('c3py1','c4py',-.012),('c4py','h1',-.06),('c4py','c4',0)]:adds['INCREMENT']+=f'{a}\t{b}\t{q}\t{-q}\n'
for k,v in adds.items():text=text.replace('ITEM\tEND\t# '+k+'\n',v+'ITEM\tEND\t# '+k+'\n')
p.write_text(text);(out/'profile.json').unlink()
results=[]
for s in ['c1ccncc1','Cc1ccccn1','CCc1ccccn1','CCCc1ccccn1']:
 r={'smiles':s}
 try:
  a=assign_polymer_parameters(Chem.MolFromSmiles(s),'opls',field_dir=out,backend_timeout=15);r.update(assigned=True);Path('/tmp/island-j122/last.data').write_text(a.data);Path('/tmp/island-j122/last.params').write_text(a.parameters)
 except Exception as e:r.update(assigned=False,failure=assignment_failure(e))
 results.append(r);print(s,r['assigned'],r.get('failure',{}).get('parameter_tuples'),r.get('failure',{}).get('categories'),flush=True)
Path('/tmp/island-j122/results.json').write_text(json.dumps(results,indent=2))
