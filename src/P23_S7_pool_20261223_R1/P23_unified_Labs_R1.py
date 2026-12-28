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

exec(part('assoc',102,140))
def labwork(l):
 y=labs[[l]].dropna();ids=A.index.intersection(y.index)
 t=first(A.loc[ids]);res=[]
 if len(t)<20 or y[l].nunique()<2:return []
 iqr=V.loc[t.index].quantile(.75)-V.loc[t.index].quantile(.25)
 ya=y*0+1
 for mode,rows in [('first',t),('within',repeated(A.loc[ids])),('all',A.loc[ids])]:
  if rows.pat.nunique()<20:continue
  rate=O.loc[rows.index].mean()
  valid=(rate>=.5)&(iqr>0)
  if mode=='within':valid&=O.loc[rows.index].groupby(rows.rnd).sum().min().gt(0)
  for k in iqr.index[valid]:
   x=V[k]/iqr[k]
   r=runone((k,mode,x,y,ya,rows.index,True,''))
   if r is None:continue
   u=runone((k,mode,x.where(O[k]==1),y,ya,rows.index,True,''))
   res.append([l,k,mode,*r[1:4],iqr[k],rate[k],*r[4][0],r[5][0,0],*([*u[1:4],*u[4][0]] if u is not None else [np.nan]*9)])
 return res
labs=labs.reindex(U)
print('LABS',labs.shape)
with Pool(nc) as p:
 z=[]
 for i,r in enumerate(p.imap_unordered(labwork,labs.columns)):
  z.extend(r)
  if i%30==0:print(i,len(z))
out=pd.DataFrame(z,columns='lab id mode n patients varying iqr real beta se df lower upper p meanbeta obs_n obs_patients obs_varying obs_beta obs_se obs_df obs_lower obs_upper obs_p'.split())
out=fdr(out,['mode']).sort_values(['mode','q','lab','id']);gz(out,'H09')
print(out.groupby('mode').q.agg(['min','size',lambda x:sum(x<=.05)]))
print('END H09')
