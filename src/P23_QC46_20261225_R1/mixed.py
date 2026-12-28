import sys
sys.modules['numexpr']=sys.modules['bottleneck']=None
from pathlib import Path
J=Path('../P23_S7_pool_20261223_R1')
import subprocess
from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open(J/"pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

K=a.index[a.rep]; v0=v.copy();v=pd.read_pickle('noneV.pkl');assert v.index.equals(v0.index)
print("C03",len(K),a.rep.sum(),sha(Path(J/'pool.pkl')))
for j in [0,1]:
 x=v[K] if j==0 else pd.read_pickle('afterV.pkl')[K]
 if j==2:x=x.loc[A.groupby('adm').rnd.transform('size')==3]
 save(A.loc[x.index,['pat','adm','rnd','off','age','sex','seq']].join(x),'mixed0'+str(j))
exec(part('lmer5',50,60))
exec(part('sharemodel',93,123).replace('run(4,0)','for(j in 0:1)run(0,j)'))
res=[]
for j in [0,1]:
 o=table('mfit0'+str(j)+'.tsv').drop(columns='batch')
 assert len(o)==len(K)*3
 ok=o.p.notna();assert ok.sum()>0 and np.allclose(student.sf(abs(o.beta/o.se),o.df)[ok]*2,o.p[ok],atol=1e-7)
 assert (o.lower[ok]<=o.beta[ok]).all() and (o.upper[ok]>=o.beta[ok]).all()
 o['qpeak']=bh(o.p,len(o)); ix=o.id.isin(a.index[a.rep]);o.loc[ix,'qrep']=bh(o.loc[ix,'p'],int(ix.sum()))
 o['set']=['before','after'][j]
 for c in ['beta','lower','upper']:o['ratio_'+c]=10**o[c]
 print('tested',j,ok.sum(),o.fit.value_counts().to_dict())
 print(o.loc[ix].groupby('contrast').qrep.agg(['count',lambda x:(x<=.05).sum()]))
 res.append(o)
o=pd.concat(res).join(a[['Name','mode','Super_Class','rep','key']],on='id')
o.to_csv('results/mixed.tsv',sep='\t',index=False)
print('END C03')
