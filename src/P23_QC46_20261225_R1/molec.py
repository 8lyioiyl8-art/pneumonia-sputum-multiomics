import sys
sys.modules['numexpr']=sys.modules['bottleneck']=None
from pathlib import Path
J=Path('../P23_S7_pool_20261223_R1')
L=Path('../P23_SV_20261225_R1')
from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open(J/"pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

assert sha(Path(J/'pool.pkl'))=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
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

exec(part('assoc',102,144).split('def work')[0])

def out(x,k):pd.DataFrame(x).to_csv('results/'+k+'.tsv',sep='\t',index=False,float_format='%.12g')
pre=pd.read_pickle('noneV.pkl')[K];post=pd.read_pickle('afterV.pkl')[K]
assert (V==post).all().all()

idx=pp.index[pp.primary];prot=px.loc[idx].T;obsP=po.loc[idx].T
tt=first(A.loc[V.index.intersection(prot.index)])
def scale(z):return z.loc[tt.index].quantile(.75)-z.loc[tt.index].quantile(.25)
before=scale(pre);after=scale(post)
def bh(p):
 assert np.isfinite(p).all()
 ix=np.argsort(p,kind='mergesort')
 r=np.empty(len(p));h=1.
 for j in range(len(ix)-1,-1,-1):
  i=ix[j];h=min(h,float(p[i])*len(ix)/(j+1));r[i]=h
 return r
summary=[];hit=[]
for key,mat,y,o in [('E03_within',log(S),pre,O),('E04_within',log(F),pre,O),('H12_first',pre/before,prot,obsP)]:
 t=np.load(J/(key+'.npz'));mode=key.split('_')[1]
 ids=y.dropna().index.intersection(mat.index).tolist()
 Y=y.loc[ids,t['y']];OO=o.loc[ids,t['y']]
 print(key,mat.shape,len(ids),Y.shape)
 if mode=='first':
  print('same eligible',set(t['names'])==set(before[(before>0)&(O.loc[tt.index].mean()>=.5)].index))
  assert (before[t['names']]>0).all()
 z=[runone((x,mode,mat[x],Y,OO,ids,True,'')) for x in t['names']]
 names,n,g,w,est,avg,real,valid=map(np.asarray,zip(*z));del z
 assert np.array_equal(valid,t['valid']) and np.array_equal(g,t['g']) and np.array_equal(n,t['n'])
 for tag,m1,m2,p2 in [('main',est,'est','q')]+([('mean',avg,'means','qm')] if mode=='within' else []):
  q=np.full(valid.shape,np.nan);q[valid]=bh(m1[:,:,5][valid]);old=t[p2];e=t[m2]
  sel=old<=.05;match=q<=.05
  summary.append([key,tag,valid.sum(),match.sum(),sel.sum(),(match&sel).sum(),sum(int(e[i,j,0]*m1[i,j,0]<0) for i,j in zip(*np.where(sel))),np.nanmin(q),np.nanmin(old)])
  if tag=='main':
   for i,j in zip(*np.where(sel|match)):
    hit.append([key,t['names'][i],t['y'][j],n[i],g[i],*m1[i,j,[0,3,4]],q[i,j],*e[i,j,[0,3,4]],old[i,j]])
  else:
   print('mean tested',valid.sum())
  del e,old
 out(pd.DataFrame(summary,columns='key term tested before after shared reversed minB minC'.split()),'families')
 T=pd.DataFrame(hit,columns='key x y n patients b lo hi q beta loC hiC qC'.split());out(T,'relations')
 print(summary[-1])
print(T[T.qC<=.05].round(5).to_string(index=False))
