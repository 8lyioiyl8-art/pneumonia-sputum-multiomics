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

h,co,firstids=pickle.load(open('fxh2_private.pkl','rb'))
d,drug,h0=pickle.load(open('expos0.pkl','rb'))
adm,fr,cm,labs,er,ab,cult=pickle.load(open('clin.pkl','rb'))
pair,px,po,pi=pickle.load(open('unifiedP.pkl','rb'))

A['hx']=A.adm.map(h['main']['count']);A['old']=d.sum(1,min_count=1);A['med']=drug.sum(1,min_count=1);A['curb']=A.adm.map(pd.to_numeric(adm.set_index('admission_id').baseline_curb65_recorded,errors='coerce'))
flag=table('fxorder_private.tsv');flags=set(flag.loc[flag.clone|flag.ended,'admission_id']);assert len(flags)==31
A['sitebatch']=A.src.eq('第一批次').astype(int)
A['psrc']=A.index.to_series().map(pair.set_index('i').src.astype(str).eq('91003').astype(int))

get=lambda n:table('out_'+n+'.tsv.gz')
f=table('fx_H05_effect.tsv');f=f[f.q<.05]
jres=[]
for t in f.itertuples():
 i,j=next((i,j)for gap,i,j in [('R1',A.index[A.rnd=='R1'],A.index[A.rnd=='R1']),*spans(A)] if gap==str(t.period))
 k=t.drug
 pre=drug.loc[i];post=drug.loc[j].set_axis(i)
 n=pre[k].eq(0)&post[k].eq(0)
 v=A.loc[i].assign(x=pre[k],last=j,prior=pre.drop(columns=k).eq(1).sum(axis=1))[n|pre[k].eq(1)]
 y=log(S[str(t.id)]) if t.level=='species' else log(F[t.id])
 for key,b in [('all',v),('sensitivity',v[~v.adm.isin(flags)])]:
  b=first(b);b['baseline']=y.loc[b.index];b['lastval']=y.loc[b['last']].values
  b['interval']=A.loc[b['last'],'day0'].values-b.day0 if t.period!='R1' else b.day0
  b=b.dropna(subset=['baseline','lastval'])
  y0=b.lastval-b.baseline if t.period!='R1' else b.lastval
  a=int(b.x.eq(0).sum());z=int(b.x.eq(1).sum())
  vals=[np.ones(len(b)),b.x,b.interval]+([b.baseline] if t.period!='R1' else [])+[b.age,b.sex,b.prior]
  vals=[q for m,q in enumerate(vals)if m<2 or len(q)>0 and np.ptp(np.array(q,float))>0]
  st='small' if min(a,z)<10 else 'limited' if len(b)<5*(len(vals)-1) else 'ok'
  r=fit(np.column_stack(vals).astype(float),y0.to_numpy()[:,None],None,hc=True) if st=='ok' else None
  jres.append([key,t.period,t.drug,t.level,t.id,t.species,t.beta,t.q,a,z,st,*(r[0] if r is not None else [np.nan]*6)])
q=pd.DataFrame(jres,columns='set period drug level id name original original_q n0 n1 status beta se df lo hi p'.split())
print(q.groupby(['set','status']).size(),q.query("set=='all'").eval('beta-original').abs().max())
assert len(q)==72;save(q,'rr_checked36')
a=get('B06_C05');a=a[a.source.isin(['SPECIES_MAIN','70000002_MAIN'])].copy()
a['gap']=a.hypothesis_id.str.split(':').str[-1].map({'R2_minus_R1':12,'R3_minus_R2':23,'R3_minus_R1':13})
a['id']=a.feature_identity.str.split('|',regex=False).str[-1].str.split(':').str[0]
assert a.gap.notna().all()
print(a.groupby(['source','gap']).q.agg(['count',lambda v:v.lt(.05).sum()]))
w=table('rr_D07.tsv');w['x']=w.x.astype(str)
w=w.merge(pd.DataFrame({'gap':[12,23,13]}),how='cross')
def add(t,k,fields,label):
 global w
 u=t[['id','gap']+fields].rename(columns={'id':k,**{i:label+i for i in fields}})
 u[k]=u[k].astype(str);u["gap"]=u.gap.astype(int);w=w.merge(u,on=[k,'gap'],how='left',validate='m:1')
for typ,c,d1 in [('SPECIES_MAIN','x','sp_'),('70000002_MAIN','y','fn_')]:
 add(a[a.source==typ],c,['effect','ci_lower','ci_upper','q','effective_n'],d1)
for n,c in [('B08','x'),('C08','y')]:
 add(get(n),c,['patients','beta','q'],n+'_')
for k in ['det','pos']:
 add(get('C07').query("type==@k"),'y',['patients','beta','q','gain','loss'],k+'_')
for k in ['N2','top','turnover']:
 add(get('D06').query("quantity==@k").rename(columns={'function':'id'}),'y',['patients','beta','q'],k+'_')
m=get('D04');m=m[m.passQC]
w=w.merge(m.rename(columns={'function':'y','species':'name_x','people':'MAGpeople','libraries':'MAGlibraries'}),on=['y','name_x'],how='left',validate='m:1')
save(w,'rr_checkedBCD')
print('n',len(w),w[['sp_q','fn_q','B08_q','C08_q','N2_q','det_q','pos_q']].count())
print('MAG',w[w.MAGpeople>0].edge.nunique())
print('overlap',w.loc[(w.sp_q<.05)&(w.fn_q<.05),'edge'].nunique())
print('809',w[w.edge==809][['x','y','name_x','beta','peopleQC']].head(1))
print('join9',w[w.x.eq('287')&w.retain].drop_duplicates('edge')[['y','peopleQC','MAGpeople']])

