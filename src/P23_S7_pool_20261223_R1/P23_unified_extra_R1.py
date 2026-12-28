from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open("pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

assert sha(Path('pool.pkl'))=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
exec(part('assoc',77,101))
def readB(s):return table(B/s)
K=a.index[a.rep];V=v[K];O=ob[K].astype(float)
h,co,firstids=pickle.load(open(B/'fxh2_private.pkl','rb'))
d,drug,h0=pickle.load(open(B/'expos0.pkl','rb'))
adm,fr,cm,labs,er,ab,cult=pickle.load(open(B/'clin.pkl','rb'))
pair,px,po,pi=pickle.load(open(B/'unifiedP.pkl','rb'))
_,pp=pickle.load(open(B/'gate.pkl','rb'))
A['hx']=A.adm.map(h['main']['count']);A['med']=drug.sum(1,min_count=1);A['curb']=A.adm.map(pd.to_numeric(adm.set_index('admission_id').baseline_curb65_recorded,errors='coerce'))
A['psrc']=A.index.to_series().map(pair.set_index('i').src.astype(str).eq('91003').astype(int))
def repeated(t):return t[t.adm.duplicated(False)]
def mdesign(cols):
 z=np.column_stack(cols).astype(float);return z[:,np.r_[True,True,np.ptp(z[:,2:],axis=0)>1e-10]]
def fdr(tab,groups):
 tab['q']=tab.groupby(groups,dropna=False).p.transform(bh);return tab

out=[];match=[]
t=table('out_H13.tsv.gz');w=t[(t['mode']=='within')&(t.family=='E03')]
for gap,i,j in spans(A):
 for lab,x in [('X',S),('F',F)]:
  z=np.load('E06'+lab+gap+'_delta.npz');kk=z['names'];ym=z['y']
  yy=delta(V,i,j)[ym].where((O.loc[i].set_axis(j)*O.loc[j])[ym]>0)
  dx=delta(log(x[kk]),i,j)
  def prod(l,r):return l.to_numpy(float).T@r.to_numpy(float)
  mm=prod(dx.notna(),yy.notna());uu=prod(dx>0,yy>0);dd=prod(dx<0,yy<0);ud=prod(dx>0,yy<0);du=prod(dx<0,yy>0)
  eq=mm-uu-dd-ud-du;assert eq.min()>=0
  np.savez_compressed('direction'+lab+gap+'.npz',x=kk,y=ym,eligible=z['valid'],observed=mm.astype('int16'),up=uu.astype('int16'),down=dd.astype('int16'),opposite=(ud+du).astype('int16'),tie=eq.astype('int16'))
  if lab=='X':
   for r in w.itertuples():
    xx=str(r.x);k=r.y
    tt=A.loc[j].assign(days=delta(A.day0,i,j),order=delta(A.seq,i,j),x=delta(log(x[xx]),i,j),y=delta(V[k],i,j),measured=yy[k].notna()).dropna(subset=['x','y'])
    for sub,b in [('all',tt),('real',tt[tt.measured]),('complete',tt[tt.adm.isin(A.groupby('adm').size().loc[lambda s:s==3].index)])]:
     mat=mdesign([np.ones(len(b)),b.x,b.age,b.sex,b.days,b.order])
     f=fit(mat,b[['y']].values,b.pat.values) if b.pat.nunique()>=max(20,5*(mat.shape[1]-1)) else None
     sign=np.sign(b.x*b.y)
     out.append([xx,k,gap,sub,len(b),b.pat.nunique(),sum(sign>0),sum(sign<0),sum(sign==0),*(f[0] if f is not None else [np.nan]*6)])
for task in ('H03','H05'):
 t=table('out_'+task+'levels.tsv.gz')
 t=t[(t.adjusted_q<=.05)&(t.tier=='primary')&t.type.isin(['history','prior_primary','new_primary'])]
 print(task,t.groupby(['exposure','period']).size().to_dict())
 gz(t,'groupHits'+task)
u=pd.DataFrame(out,columns='x id gap scope n patients same opposite tie beta se df lower upper p'.split())
gz(u,'E06check')
print(u[u.scope=='all'].to_string(index=False))
q=table('out_E05.tsv.gz');q=q[q.subset=='joint'].copy()
p=q.pivot(index=['x','f','id','mode'],columns='pair',values='eligible')
qs=q.pivot(index=['x','f','id','mode'],columns='pair',values='q_local')
print('triples eligible',p.all(1).groupby(level='mode').sum(),'pass',qs.le(.05).all(1).groupby(level='mode').sum())
d=table('out_E06joint.tsv.gz')
print(d.groupby('period').patients.agg(['max','median',lambda u:sum(u>=20)]))
print('END extra')
