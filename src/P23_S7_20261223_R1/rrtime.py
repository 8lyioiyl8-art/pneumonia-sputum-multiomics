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

from openpyxl import load_workbook
wb=load_workbook(next((P/'02_RawData/_metadata').glob('*样本*xlsx')),data_only=True,read_only=True)
v=list(wb['样本筛选'].values);print(v[0][:13]);w=pd.DataFrame(v[1:]);print('matches',w[5].isin(A.s).sum(),w[5].isin(U).sum())
w=w[w[5].isin(A.s)]
for k in (9,10):
 print(k,w[k].notna().sum(),pd.to_datetime(w[k],errors='coerce').dt.strftime('%H:%M:%S').value_counts().head())
print('counts',A.hx.isna().sum(),A.curb.notna().sum(),A.loc[A.curb.notna(),'pat'].nunique())
print('same',drug.isna().sum().sum(),drug.isna().any(axis=1).sum(),A[drug.isna().any(axis=1)].pat.nunique())
print('drug0',drug.isna().all(axis=1).sum(),ab.start.isna().sum())
ab['startd']=ab.start.str[:10]
assert ab.startd.str.match(r'^\d{4}-\d{2}-\d{2}').all()
u=ab.groupby(['admission_id','drug']).startd.min().unstack().reindex(index=A.adm,columns=drug.columns).set_axis(A.index)
same=u.eq(A.day,axis='index')
print('same-day',same.sum().sum(),same.any(axis=1).sum(),A[same.any(axis=1)].pat.nunique(),'NA not same',(drug.isna()&~same).sum().sum(),'same not NA',(same&drug.notna()).sum().sum())
def hc(y,terms):
 x=np.column_stack([np.ones(len(y))]+terms).astype(float)
 x=x[:,[i for i in range(x.shape[1]) if i<2 or np.ptp(x[:,i])>0]]
 if x.shape[0]<x.shape[1]+5:return [np.nan]*8
 r=fit(x,y.values[:,None],None,hc=True)
 if r is None:return [np.nan]*8
 bb=np.linalg.pinv(x);lev=(x*bb.T).sum(1);loo=r[0,0]-bb[1]*(y.values-x@(bb@y.values))/(1-lev)
 return [*r[0],loo.min(),loo.max()]
out=[];ex=[];sv=[]
for gap,i,j in spans(A):
 b=A.loc[i].assign(last=j,base=SH.loc[i].Shannon,change=delta(SH,i,j).Shannon.values,days=A.loc[j,'day0'].values-A.loc[i,'day0'].values)
 c=b[b.adm.isin(firstids)].dropna(subset=['hx']).copy()
 for k in [1,2]:
  f=c[c.hx.clip(upper=2).isin([0,k])];x=f.hx.gt(0).astype(int)
  out.append([gap,k,(x==0).sum(),x.sum(),f.change[x==0].mean(),f.change[x==1].mean(),*hc(f.change,[x,f.age,f.sex,f.base,f.days])])
 r=first(b.dropna(subset=['curb']));sv.append([gap,len(r),r.curb.nunique(),r.change.mean(),*hc(r.change,[r.curb,r.base])])
 for typ,dr in [('dated',drug),('before',drug.mask(same,1)),('after',drug.mask(same,0))]:
  pre=dr.loc[i];post=dr.loc[j].set_axis(i)
  new=pre.eq(0)&post.eq(1);absent=pre.eq(0)&post.eq(0)
  for k in dr:
   if k=='unknown':continue
   w0=b.assign(x=new[k].astype(int),other=new.drop(columns=k).sum(axis=1),prior=pre.drop(columns=k).eq(1).sum(axis=1))[new[k]|absent[k]]
   for subset in ('all','sensitivity'):
    w=first(w0 if subset=='all' else w0[~w0.adm.isin(flags)])
    n0=(w.x==0).sum();n1=w.x.sum()
    est=hc(w.change,[w.x,w.days,w.base,w.prior,w.other]) if min(n0,n1)>=5 else [np.nan]*8
    ex.append([gap,typ,subset,k,n0,n1,w.change[w.x==0].mean(),w.change[w.x==1].mean(),*est])
for rows,fields,n in [(ex,'gap scenario subset drug n0 n1 change0 change1','H05'),(out,'gap count n0 n1 change0 change1','H02'),(sv,'gap patients distinct_scores change','severity')]:
 t=pd.DataFrame(rows,columns=(fields+' beta se df lo hi p loo_min loo_max').split());t['q_exploratory']=bh(t.p,t.p.notna().sum());save(t,'rr_timing') if n=='H05' else None
 print(n,t[t.drug.eq('quinolone')&t.gap.eq('13')].to_string(index=False) if n=='H05' else t.to_string(index=False))

f=table('fx_H05_effect.tsv')
print(f.query("period=='13' & drug=='quinolone' & exposure=='new' & mode=='firstEligible' & level=='Shannon'")[['beta','lo','hi','q']])
print('net overlap',table('rr_labpairs.tsv').query("cross").to_string(index=False))
print('C',table('out_C07.tsv.gz').gap.unique(),table('out_D06.tsv.gz').gap.unique())
print('D',table('out_D04.tsv.gz').passQC.value_counts(),table('out_D07.tsv.gz').shape)
print('links',table('rr_E01_links.tsv').query("tier=='exact'").shape)
print('h5r',table('fx_H05_recheck.tsv')[['n0_excluded','n1_excluded','q_excluded']].count())
print('H05same',table('fx_H05_support.tsv').query("source=='full' & drug=='quinolone'"))

