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

def anch():
 links=readB('rr_E01_links.tsv')
 links=links[links.tier=='exact'].copy()
 links['id']=links.ID.map(a.key).map(a.loc[K].reset_index().set_index('key').iloc[:,0])
 links=links[links.pathway.isin(F.columns)&links.id.notna()].drop_duplicates(['pathway','id'])
 return links[['pathway','id']].rename(columns={'pathway':'f'})
pairs0=anch()
tax=pd.DataFrame([(k,N[k]) for k in S.columns],columns=['x','species'])
tax=tax[~tax.species.duplicated(keep=False)&tax.species.ne('?')]
car=readB('out_D04.tsv.gz');car=car[car.passQC==True].rename(columns={'function':'f'}).merge(tax,on='species')
trip=car.merge(pairs0,on='f').drop_duplicates(['x','f','id'])
print('dims pairs',pairs0.shape,'triples',trip.shape,trip.nunique().to_dict(),flush=True)

gz(pairs0,'E01pairs')
def work(arg):
 key,f,m=arg
 r=[];b=A.assign(x=log(F[f]),y=V[m],obs=O[m],dx=A.adm.map(h['main'][key])).dropna(subset=['dx','x','y','hx'])
 for typ,w in [('base',b),('comorbid',b),('observed',b[b.obs==1])]:
  u=repeated(w);mu=u.x.groupby(u.adm).transform('mean');dev=u.x-mu
  n0,n1=[u.pat[(u.dx==g)&(abs(dev)>1e-10)].nunique() for g in (0,1)]
  p=u.pat.nunique()
  ok=min(n0,n1)>=10 and p>=50 and all(u.obs[u.dx==g].mean()>=.5 for g in (0,1))
  z=[typ,key,f,m,len(u),p,n0,n1,ok]
  if ok:
   X0=mdesign([np.ones(len(u)),dev,u.dx,dev*u.dx,mu,u.age,u.sex,u.off,u.rnd=='R2',u.rnd=='R3',u.seq]+([u.hx-u.dx] if typ!='base' else []))
   for i in [1,3,2]:
    t=X0.copy()
    if i==2:t[:,3]=t[:,1]*(1-t[:,2])
    val=fit(t,u[['y']].values,u.pat.values,pos=3 if i==3 else 1) if p>=5*(t.shape[1]-1) else None
    z+=list(val[0]) if val is not None else [np.nan]*6
  else:z+=[np.nan]*18
  r.append(z)
 return r
cats=[key for key in co if h['main'].loc[list(firstids),key].sum()>=10]
print(cats)
with Pool(nc)as p:out=sum(p.map(work,[(k,f,m) for k in cats for f,m in pairs0.values],chunksize=8),[])
z=pd.DataFrame(out,columns='subset history f id n patients variable0 variable1 eligible'.split()+[k+c for k in ('ref_','','with_') for c in 'beta se df lower upper p'.split()])
z.loc[z.eligible,'q']=z[z.eligible].groupby('subset').p.transform(bh)
gz(z,'H03int');print(z.groupby('subset').q.agg(['size','count','min']))
print('END int')
