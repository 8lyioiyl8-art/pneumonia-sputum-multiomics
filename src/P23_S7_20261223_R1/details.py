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

X,Y,N,tp,ad,sh=pickle.load(open('base.pkl','rb'))
S=X.reindex(U);F=Y.reindex(U);I=F.dropna().index
SH=pd.DataFrame({'Shannon':pd.Series(sh)}).reindex(U)
def first(a):return a.sort_values(['day','adm']).drop_duplicates('pat')
def delta(t,i,j):return t.reindex(j)-t.reindex(i).set_axis(j)
def site(t):
 ids=sorted(tp)
 return t.reindex([tp[i]for i in ids]).set_axis(ids)

def rd(n):return table('out_'+n+'.tsv.gz')
u=rd('B06_C05')
for g,v in u.groupby('source'):
 print('old',g,len(v),v.p.count(),sum(v.q<=.05),v[v.q<=.05].feature_identity.nunique(),str(v.hypothesis_id.iloc[0])[:100])
for n in ['B03','C03','C07','C08throat','C08healthy','E05','E02','H13labs','H14','H15','prior_Within','historic_review01_25_ledger','historic_audit01_09_compare','historic_audit01_15_summary','historic_community01_20_baseline','historic_attrib01_11_boot','historic_detail01_21_transition']:
 if not Path('out_'+n+'.tsv.gz').exists():continue
 o=rd(n);print(n,len(o),','.join(o.columns)[:175])
 if 'q'in o:print('q',o.q.count(),(o.q<=.05).sum())
 if n=='E02':print(o[o.q<=.05].round(4).values.tolist()[:5])
 if n=='E05':print(o.groupby(['mode','pair']).p.agg(['size','count']).to_dict())
 if n=='C07':print(o[o.q<=.05].round(4).values.tolist()[:3])
 if n=='C03':
  b=table('out_C03loo.tsv')
  a=o[(o.observed==0)&(o.qrep<=.05)].merge(b,on=['id','batch','contrast']).merge(o[o.observed==1][['id','batch','contrast','qrep','beta']],on=['id','batch','contrast'],suffixes=('','_real'))
  print('C03',a.groupby('batch').agg({'id':'nunique','flag':'sum','qjoint':lambda x:sum(x<=.05),'qrep_real':lambda x:sum(x<=.05)}),a.groupby(['batch','contrast']).size().to_dict(),sum(a.low*a.high<0),sum(a.beta*a.beta_real<0))
  print(a.sort_values('qrep')[['Name','contrast','batch','beta','lower','upper','qrep','core','flag']].head(4).values.tolist())
 if n=='historic_review01_25_ledger':
  print(o[o.source.str.contains('hannon',na=False)][['family','source','target','timing','beta','q']].head(6).values.tolist())
 if n=='B03':print(o[(o['index'].isin(['Bray','Shannon','switch']))&o.gap.isin(['R1','R2','R3','12','13','23'])][['site','gap','index','n','beta']].round(4).values.tolist())
print('lab stats',rd('A07').rep.max(),rd('A07').use.max())
print('prot',pp.loc[pp.primary].jointreal.describe().to_dict())
print('sample',[(k,len(v))for k,v in L['H'].items()if k.startswith('CLIN')])
print('ds',rd('B04').groupby(['site','rnd']).head(2)[['site','rnd','name','n','present','dominant','mean']].round(4).values.tolist())

