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

import importlib.util
print('xlrd',importlib.util.find_spec('xlrd'))
m=adm[adm.admission_id.isin(A.adm)]
names=[str(int(x))+'-'+str(y)[:10].replace('-','') for x,y in zip(m.medical_record_id,m.admission_time)]
print('n',len(set(names)))

import xlrd
z=zipfile.ZipFile('rrclinical_private.zip')
assert sha(Path('rrclinical_private.zip'))=='c3ad3a2904ffe2f2b7e11a5d75f97e95142a4c31f9d8be96c7bd75775676212d'
files=[];rec=[];formats=collections.Counter()
def tm(x):
 if x.ctype==3:return xlrd.xldate_as_datetime(x.value,bk.datemode).strftime('%Y-%m-%d %H:%M:%S')
 return str(x.value).strip().replace('T',' ')[:19]
for a,n in zip(m.admission_id,names):
 for j,k in enumerate(('临时','长期')):
  key=hashlib.sha256(('p23rr@'+n).encode()).hexdigest()+'_'+str(j)+'.xls'
  buf=z.read(key)
  bk=xlrd.open_workbook(file_contents=buf)
  w=bk.sheet_by_index(0);c=w.row_values(0);formats[tuple(c[:3])]+=1
  files.append([a,k,w.nrows-1,hashlib.sha256(buf).hexdigest()])
  if '医嘱名称' not in c:continue
  for i in range(1,w.nrows):
   l=w.row(i);rec.append([a,k,i+1,str(l[c.index('医嘱名称')].value).strip(),tm(l[c.index('开嘱时间')]),tm(l[c.index('停嘱时间')])if '停嘱时间'in c else ''])
print('formats',len(formats),len(files),len(rec))
t=pd.DataFrame(rec,columns='admission_id kind xlsrow name start stop'.split())
t['hash']=t.admission_id.map(dict(zip(m.admission_id,range(1,122))))
raw=t.copy()
for x,y in [('原字段_医嘱名称_JSON','name'),('原字段_医嘱类型_JSON','kind'),('original_normalized_stop_JSON','stop')]:ab[y]=ab[x].map(json.loads).fillna('').astype(str).str.strip()
for x in ('start','stop'):ab[x]=ab[x].str.replace('T',' ').str[:19]
for cols in [['admission_id','kind','name'],['admission_id','kind','name','start'],['admission_id','kind','name','start','stop']]:
 def num(t):return t.assign(rankid=t.groupby(cols).cumcount())
 s=num(ab).merge(num(raw),on=cols+['rankid'],how='left',validate='1:1',suffixes=['','_raw'])
 print(cols,s.xlsrow.notna().sum(),s.kind.value_counts().to_dict())
s['time']=s.xlsrow.notna()
out=s.groupby(['admission_id','kind']).agg(Rx=('name','size'),exact=('time','sum')).reset_index()
fi=pd.DataFrame(files,columns=['admission_id','kind','rows','sha256'])
fi['code']=fi.admission_id.map(dict(zip(m.admission_id,['K%03d'%i for i in range(1,122)])))
save(fi.merge(out,how='left').drop(columns='admission_id').fillna(0),'rr_order')
print('unique',fi.groupby('kind').sha256.nunique())
print('miss',s.loc[~s.time].groupby('kind').size())
print('raw',t.groupby('kind').size())
print('flag',s.groupby(['name','start','stop']).patient_id.transform('nunique').gt(1).sum())
import gzip
g=table('fx_E01_reaction_review.tsv')
rset=set(g[g.gap=='no_equation'].reaction)
for name in ('rr_ref_mnx3.gz','rr_ref_mnx30.gz','rr_mnx_4.4_reac_xref.tsv.gz','rr_mnx_4.0_reac_xref.tsv.gz'):
 hits=[l.strip().split('\t')for l in gzip.open(name,'rt')if l.startswith('metacyc') and l.split('\t')[0].split(':')[-1] in rset]
 print(name,len(hits),[l[0]+':'+str(l[2:])[:55]for l in hits if 'metacycM' not in str(l)][:21])

