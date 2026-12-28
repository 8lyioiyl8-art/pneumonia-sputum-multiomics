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

assert sha(Path('gate.pkl'))=='cc262fcb5f0f735a8dbb21dc237cadccc6bc018f3be07f2045a713a1705664c5'
data,pp=pickle.load(open('gate.pkl','rb'))
pair,px,po,pi=pickle.load(open('unifiedP.pkl','rb'))
aa=pd.DataFrame(L['cov']).T.loc[U]
A['age']=aa.age_years.astype(float);A['sex']=(aa.sex=='male').astype(float);A['day0']=aa.elapsed_days.astype(float);A['off']=A.day0-A.groupby('rnd').day0.transform('median')
A['src']=aa.recorded_batch
for k,(a,r,v,ob) in data.items():
 A.loc[r.index,'seq']=r.order-r.order.mean();A.loc[r.index,'batch']=k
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

ds=[];co=[];rs=[];contr=[];rawdist={}
for k,(a,r,v,ob) in data.items():
 ar=A.loc[r.index];z=a[a.rep];x=v[z.index];u=ob[z.index];s=x.where(u>0)
 for h in ['R1','R2','R3']:
  ids=ar.index[ar.rnd==h];real=s.loc[ids]
  ds.append(pd.DataFrame(dict(batch=k,rnd=h,n=len(ids),observed=real.count(),people=real.groupby(ar.pat).count().gt(0).sum(),mean_equal=real.groupby(ar.pat).mean().mean(),median=real.median(),q25=real.quantile(.25),q75=real.quantile(.75),processed=x.loc[ids].median())).reset_index())
 triple=ar.reset_index().pivot(index='adm',columns='rnd',values='i').dropna();i,j,l=triple.values.T
 d=s.loc[j].values-s.loc[i].values;e=s.loc[l].values-s.loc[j].values
 rs.append(pd.DataFrame(dict(batch=k,n=len(i),measured=np.isfinite(e+d).sum(0),up=((d>0)&(e>0)).sum(0),down=((d<0)&(e<0)).sum(0),peak=((d>0)&(e<0)).sum(0),valley=((d<0)&(e>0)).sum(0),flat=(((d==0)|(e==0))&np.isfinite(e+d)).sum(0),end=np.nanmedian(e+d,axis=0)),index=x.columns).reset_index())
 co.append(pd.DataFrame(dict(batch=k,mean=x.mean(),sd=x.std(),median=x.median(),mad=(x-x.median()).abs().median())).reset_index())
 for mode,zz in z.groupby('mode'):
  for lab,ix in [('all',zz.index)]+list(zz.groupby('Super_Class').groups.items()):
   for robust in [0,1]:
    w=x[ix];w=(w-w.mean())/w.std() if not robust else (w-w.median())/(w-w.median()).abs().median().replace(0,np.nan);w=w.dropna(axis=1)
    if not w.shape[1]:continue
    def dist(i,j):return np.sqrt(((w.loc[i].values-w.loc[j].values)**2).mean(axis=1))
    for gap,ii,jj in spans(ar):
     b=dist(ii,jj);contr.append([k,mode,lab,w.shape[1],robust,gap,*ci(b,ar.loc[ii,'pat'])])
     if lab=='all' and not robust:rawdist[k,mode,gap]=pd.Series(b,index=jj)
    for gap,b in [('23-12',dist(j,l)-dist(i,j)),('13-12',dist(i,l)-dist(i,j))]:
     contr.append([k,mode,lab,w.shape[1],robust,gap,*ci(b,ar.loc[i,'pat'])])
for name,t in [('C01',ds),('C04',rs),('C02params',co)]:gz(pd.concat(t),name)
gz(pd.DataFrame(contr,columns=['batch','mode','category','features','robust','gap']+cc),'C02')
pickle.dump(rawdist,open('dist.pkl','wb'))
print('OK',len(contr))

