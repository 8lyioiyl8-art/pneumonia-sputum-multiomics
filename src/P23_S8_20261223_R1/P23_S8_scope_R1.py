from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
J=Path.cwd().parent/'P23_S7_pool_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
exec(part('assoc',77,101))
def loadp(f):return pickle.load(open(f,'rb'))
a,v,ob,A=loadp(J/'pool.pkl')
h,co,firstids=loadp(B/'fxh2_private.pkl')
_,drug,_=loadp(B/'expos0.pkl')
adm,fr,cm,labs,er,ab,cult=loadp(B/'clin.pkl')
pair,px,po,pi=loadp(B/'unifiedP.pkl')
A['hx']=A.adm.map(h['main']['count'])
assert sha(J/'pool.pkl')=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
inputs=[B/f for f in 'assoc.py base.pkl strata.pkl fxh2_private.pkl expos0.pkl clin.pkl unifiedP.pkl fx_E01_membership.tsv'.split()]+[J/f for f in 'pool.pkl private_joined_dist.pkl out_E02check.tsv.gz out_E01pairs.tsv.gz'.split()]
def freeze():return {str(f.relative_to(W.parent)):sha(f)for f in inputs}

assert len(A)==340 and A.adm.nunique()==121 and A.pat.nunique()==110 and a.rep.sum()==1301
Path('inputs.json').write_text(json.dumps(freeze(),indent=2))
for k,x in [('A',A),('F',F),('S',S),('drug',drug),('labs',labs),('pair',pair),('px',px),('po',po),('pi',pi),('dd',loadp(J/'private_joined_dist.pkl')),('E01',table(J/'out_E01pairs.tsv.gz')),('ad',ad)]:
 print(k,type(x),getattr(x,'shape',None))
 if hasattr(x,'columns'):print(list(x.columns)[:15],x.index.name,len(A.index.intersection(x.index)))
print('labs',list(labs.columns))
print('names',a.columns, S.sum(axis=1).describe(), F.sum(axis=1).describe())
print('L',list(L.keys()),list(by[U[0]].keys()))
print('end')
