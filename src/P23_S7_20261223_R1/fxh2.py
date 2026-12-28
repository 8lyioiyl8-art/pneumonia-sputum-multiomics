from pathlib import Path
import os,sys,hashlib,zipfile,pickle,io,collections,json
assert os.environ.get('SLURM_JOB_ID')
os.umask(0o077)
W=Path.cwd();P=W.parents[2];D=P/'06_Process/work';R=P.parent/'shared/06_Process/work/inputs_R12/COMMON_MATRIX_BUNDLES'
M=Path(__import__('os').environ['P23_DATA_HOME'])/'inputs/assays/metabolomics/sputum/ASSAY91004/Report'
MD=M/'results_origin/1_Quality_Control/1.3_DataPreprocess'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def lock():
 f=D/'P23_R77_LOCK_R1_SERVER_ONLY.pkl'
 assert sha(f)=='c4f5dad778280addd075fc2247791ea3e4a278a51ac5e713d52d0d37e29c8eeb'
 return pickle.loads(f.read_bytes())

import re
ev=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/source/evn/envs'
for k in ['p1-clinical-statistics','p1-control']:
 sys.path.append(str(ev/k/'lib/python3.11/site-packages'))
import numpy as np,pandas as pd
def cols(code,mode):
 return pd.DataFrame(json.loads((R/f'MATRIX_BUNDLE_ASSAY{code}_CURRENT/product/{mode}_columns.json').read_bytes()))
q=zipfile.ZipFile('QP.zip')
def table(f):return pd.read_csv(f,sep='\t',low_memory=False)
def save(t,n):t.to_csv(n+'.tsv',sep='\t',index=False)
def report(n,t):print(n,t,flush=True)

L=lock()
by=L['by'];U=sorted(L['U'])
meta=json.loads((R.parent/'PORTFOLIO_FORMAL_METADATA_20261203_R1/P23/metadata.json').read_bytes())
A=pd.DataFrame([dict(i=i,s=by[i]['sample_id'],pat=by[i]['patient_id'],adm=by[i]['admission_id'],day=by[i]['sample_time'][:10],rnd=L['rr'][by[i]['analysis_round']]) for i in U]).set_index('i')
print('meta',list(meta.keys()),list(L['cov'][U[0]]))

aa=pd.DataFrame(L['cov']).T.loc[U]
A['age']=aa.age_years.astype(float);A['sex']=(aa.sex=='male').astype(float);A['day0']=aa.elapsed_days.astype(float);A['off']=A.day0-A.groupby('rnd').day0.transform('median')
A['src']=aa.recorded_batch
C=P/'05_Audit_Code/code';T=P/'03_Results/Tables'
def old(n):return (C/('P23_F25_20261221_'+n+'.py')).read_text(encoding='utf-8-sig')
def zread(n):return zipfile.ZipFile(D/('P23_F25_20261221_'+n+'.zip'))
def csv7(n):return pd.read_csv(P/('02_RawData/_metadata/P23_'+n+'_20261114_R1.csv'),dtype=str,keep_default_na=False)
def spans(a):
 for h,l in ('12','23','13'):
  u=a.reset_index().pivot(index='adm',columns='rnd',values='i').reindex(columns=['R'+h,'R'+l]).dropna()
  yield h+l,*u.values.T
def gz(df,n):df.to_csv('out_'+n+'.tsv.gz',sep='\t',index=False,float_format='%.10g',compression={'method':'gzip','compresslevel':2})

from scipy.stats import t as student,binomtest
from scipy.spatial.distance import braycurtis
def bh(p,m=None):
 p=np.asarray(p);i=np.where(np.isfinite(p))[0];i=i[np.argsort(p[i])]
 q=np.full(len(p),np.nan);q[i]=np.minimum(1,np.minimum.accumulate((p[i]*(m or len(p))/np.arange(1,len(i)+1))[::-1])[::-1]);return q
def ci(x,g,boot=True):
 x=np.atleast_1d(x);g=np.asarray(g);z=np.isfinite(x);x=x[z];g=g[z];u,c=np.unique(g,return_inverse=True);G=len(u);n=len(x)
 if G<2:return [n,G,np.mean(x)if n else np.nan]+[np.nan]*7
 b=x.mean();nn=np.bincount(c);s=np.bincount(c,weights=x);se=np.linalg.norm((s-nn*b)/np.sqrt(1-nn/n))/n
 a=nn/(n-nn);df=n*n/(np.sum(nn**2)+ (a@a)**2-np.sum(a**4)) if False else (n**2)/(np.sum(nn**2)+np.sum(nn*a)**2-np.sum((nn*a)**2))
 d=student.ppf(.975,df)*se
 l,h=np.nan,np.nan
 if boot:
  w=np.random.default_rng(20261223).multinomial(G,[1/G]*G,2000);l,h=np.quantile((w@s)/(w@nn),[.025,.975])
 return [n,G,b,se,df,b-d,b+d,2*student.sf(abs(b/se),df)if se>1e-14 else np.nan,l,h]
cc='n patients beta se df lower upper p boot025 boot975'.split()
def log(x):return np.log2(x+1e-6)

X,Y,N,tp,ad,sh=pickle.load(open('base.pkl','rb'))
S=X.reindex(U);F=Y.reindex(U);I=F.dropna().index
SH=pd.DataFrame({'Shannon':pd.Series(sh)}).reindex(U)
def first(a):return a.sort_values(['day','adm']).drop_duplicates('pat')
def delta(t,i,j):return t.reindex(j)-t.reindex(i).set_axis(j)
def site(t):
 ids=sorted(tp)
 return t.reindex([tp[i]for i in ids]).set_axis(ids)

from scipy.special import stdtr
from multiprocessing import Pool
nc=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
def fit(x,y,g,pos=1,hc=False):
 n,m=x.shape
 if np.linalg.matrix_rank(x)<m:return None
 T=np.linalg.inv(x.T@x);w=T@x.T;b=w@y;e=y-x@b
 if hc:
  h=1-(x*w.T).sum(1)
  if min(h)<1.e-8:return None
  se=np.linalg.norm((w[pos]/h)[:,None]*e,axis=0);df=n-m
 else:
  gu,gi,c=np.unique(g,return_inverse=True,return_counts=True);order=np.argsort(gi);ids=np.r_[0,c.cumsum()]
  v=np.zeros((len(c),n));single=np.where(c==1)[0];sel=order[ids[single]]
  h=1-(x[sel]*w[:,sel].T).sum(1)
  if len(h) and min(h)<1e-8:return None
  v[single,sel]=w[pos,sel]/np.sqrt(h)
  for p in np.where(c>1)[0]:
   j=order[ids[p]:ids[p+1]];u,r=np.linalg.eigh(np.eye(c[p])-x[j]@w[:,j])
   if u.min()<1e-8:return None
   v[p,j]=r@((r.T@w[pos,j])/np.sqrt(u))
  vv=v@x;z=np.diag((v*v).sum(1))-vv@T@vv.T
  df=z.trace()**2/(z*z).sum();se=np.linalg.norm(v@e,axis=0)
 h=student.ppf(.975,df)*se;u=stdtr(df,-abs(b[pos]/np.where(se>1e-12,se,np.nan)))*2
 return np.column_stack([b[pos],se,np.full(len(se),df),b[pos]-h,b[pos]+h,u])

def out(df,n):df.to_csv('fx_'+n+'.tsv',sep='\t',index=False,float_format='%.10g')
def fdr(o,by):
 o['q']=o.groupby(by,dropna=False).p.transform(lambda p:bh(p,int(p.notna().sum())))
 return o
def mat(x,v):
 return pd.DataFrame({k:{j:t[v] for (p,j),t in []} for k in []})
h,co,firstids=pickle.load(open('fxh2_private.pkl','rb'))
_,n2=pickle.load(open('share.pkl','rb'))
def mk(v):
 z=collections.defaultdict(dict)
 for (p,i),t in n2.items():z[p][i]=t[v]
 return pd.DataFrame(z).reindex(index=U,columns=F.columns)
S=S.loc[:,S.count()>=5]
MATS={'Shannon':SH,'species':log(S),'pathway':log(F),'N2':mk(1),'top':mk(2)}
def design(values):
 b=np.vstack([np.ones(len(values[0])),*values]).T.astype(float)
 return b[:,[k for k in range(b.shape[1])if k<2 or np.ptp(b[:,k])>1e-9]]
def nums(z):
 return [z.pat[z.x==k].nunique()for k in (0,1)]
def overlap(z):
 ok=[]
 for _,t in z.groupby('sex'):
  w=t.groupby('x').age.agg(['min','max'])
  if len(w)==2:ok+=t.index[t.age.between(w['min'].max(),w['max'].min())].tolist()
 return z.loc[ok]
def step(v):
 for gap,i,j in [('R1',A.index[A.rnd=='R1'].to_numpy(),A.index[A.rnd=='R1'].to_numpy()),*spans(A)]:
  z=A.loc[i].copy();z['last']=j;z['days']=z.day0 if gap=='R1' else A.loc[j,'day0'].values-z.day0
  if v!='all':z=z[z.adm.isin(firstids)]
  yield gap,z
def data_blocks(z,gap):
 for lv,t in MATS.items():
  a=t.loc[z.index].values;b=t.loc[z['last']].values
  yield lv,t.columns,a,b if gap=='R1' else b-a

from scipy.spatial.distance import pdist,squareform
from scipy.stats import f_oneway
Xfull=X.loc[U].fillna(0)
rng=np.random.default_rng(231218)
def comm(z):
 n=len(z);group=z.x.values;dist=squareform(pdist(Xfull.loc[z.index].values,'braycurtis'))
 J=np.eye(n)-1/n;G=-J@(dist*dist)@J/2
 cov=design([z.age,z.sex,z.extra]) if z.extra.notna().all() else design([z.age,z.sex])
 if np.ptp(z.age)==0:return [np.nan]*4
 Q=np.linalg.qr(cov)[0];R0=np.eye(n)-Q@Q.T;u=R0@group
 if np.linalg.norm(u)<1e-6:return [np.nan]*4
 u=u/np.linalg.norm(u);H=R0@G@R0
 score=u@H@u;obs=score/(H.trace()-score)
 vals,vec=np.linalg.eigh(G);coord=vec[:,vals>0]*np.sqrt(vals[vals>0]);cent=pd.DataFrame(coord).groupby(group).transform('mean').values
 disp=np.linalg.norm(coord-cent,axis=1);fp=f_oneway(disp[group==1],disp[group==0])
 arr=np.tile(np.arange(n),(9999,1))
 for _,ss in z.reset_index().groupby(['sex','src']):
  ii=ss.index.values;arr[:,ii]=ii[rng.random((9999,len(ii))).argsort(axis=1)]
 num=((u[arr]@H)*u[arr]).sum(1)
 tot=H.trace()-sum(((a[arr]@H)*a[arr]).sum(1)for a in Q.T)
 return [score/H.trace(),(1+(num/(tot-num)>=obs-1e-12).sum())/10000,fp.statistic,fp.pvalue]
def groups(v,b):
 m=h['main'if v=='all'else v].loc[b.adm].set_axis(b.index)
 n=m['count'];c=n.notna()
 for key,x in [('1 vs 0',(n==1).astype(float).where(n<=1)),('2+ vs 0',(n>=2).astype(float).where(n!=1)),('2+ vs 1',(n>=2).astype(float).where(n>=1)),('count',n),('systems',m.systems)]:
  yield key,x.where(c),None
 for key in co:
  yield key,m[key],n-m[key]
from collections import defaultdict
stat=[];groups_log=[];res=[];des=[];checks=[]
for v in ['main','dx','strict','all']:
 for gap,b in step(v):
  for name,x,other in groups(v,b):
   z=b.assign(x=x,extra=other if other is not None else np.nan).dropna(subset=['x'])
   multiple=name in ('count','systems')
   u=z.copy() if multiple or name not in co else overlap(z)
   start=[v,gap,name]
   nn=nums(u)if not multiple else [u.pat.nunique()]*2
   eligible=min(nn)>=10 and u.x.nunique()>=2
   groups_log.append(start+[len(z),z.pat.nunique(),*nums(z),len(u),*nn,('eligible'if eligible else 'insufficient overlap'if min(nums(z))>=10 else 'small group')])
   if not multiple:
    for k,q in z.groupby('x'):
     y=SH.loc[q['last']].values[:,0]-(0 if gap=='R1' else SH.loc[q.index].values[:,0])
     des.append(start+[k,len(q),q.pat.nunique(),q.age.median(),q.sex.sum(),y.mean(),*np.quantile(y,[.25,.5,.75])])
   if not eligible:continue
   if gap=='R1' and not multiple and v!='all':
    stat.append(start+nn+comm(u))
   for lv,keys,b0,y in data_blocks(u,gap):
    valid=np.isfinite(y)
    if not multiple:ok=(valid[u.x==0].sum(0)>=10)&(valid[u.x==1].sum(0)>=10)
    else:ok=valid.sum(0)>=20
    checks.append(start+[lv,len(keys),int(ok.sum())])
    masks=defaultdict(list)
    for j in np.flatnonzero(ok):masks[valid[:,j].tobytes()].append(j)
    for ids in masks.values():
     sel=valid[:,ids[0]];r=u[sel];g=r.pat.to_numpy();x=r.x.to_numpy();ng=r.pat.nunique()
     if (not multiple and min(nums(r))<10)or (multiple and (ng<20 or r.x.nunique()<3)):continue
     values=[x,r.age,r.sex,r.days]
     if other is not None:values.append(r.extra)
     a=design(values)
     if ng<max(20,5*(a.shape[1]-1)):continue
     yy=y[sel][:,ids];w=fit(a,yy,g,hc=v!='all')
     if w is None:continue
     if multiple:n0=n1=None;m0=m1=np.full(len(ids),np.nan)
     else:n0,n1=nums(r);m0=yy[x==0].mean(0);m1=yy[x==1].mean(0)
     for ix,k in enumerate(ids):
      if np.isfinite(w[ix,5]):res.append(start+[lv,keys[k],N.get(keys[k],'')if lv=='species' else '',ng,n0,n1,m0[ix],m1[ix],*w[ix]])
  print('processed',v,gap,len(res),flush=True)
head='version period exposure '.split()
for rows,cols,nm in [(groups_log,'rows participants pre0 pre1 shared_rows n0 n1 status','groups'),(des,'group rows people age_median males mean q25 median q75','distribution'),(checks,'level tested_scope adequate_rows','coverage')]:
 out(pd.DataFrame(rows,columns=head+cols.split()),'H02_'+nm)
o=pd.DataFrame(stat,columns=head+'n0 n1 partial_R2 p dispersion_F dispersion_p'.split());out(fdr(o,['version']),'H02_community')
o=pd.DataFrame(res,columns=head+'level id species people n0 n1 mean0 mean1 beta se df lo hi p'.split())
o['family']=np.where(o.period=='R1','initial','change')
out(fdr(o,['version','level','family']),'H02_effect')
print(o[o.version=='main'].groupby(['level','family']).q.agg(['count','min',lambda a:(a<.05).sum()]))

