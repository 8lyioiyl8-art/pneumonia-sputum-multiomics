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
  u=a.rename_axis("i").reset_index().pivot(index='adm',columns='rnd',values='i').reindex(columns=['R'+h,'R'+l]).dropna()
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

di=pickle.load(open('strata.pkl','rb'))
import collections
n2={};members=collections.defaultdict(list);details=[];stats=[];states=[]
for (p,i),row in di.items():
 t=row.get('total',0)
 d={k.split('.s__')[-1].replace('_',' '):v for k,v in row.items() if '.s__' in k and v>0}
 s=sum(d.values())
 if s>0 and t>0:
  v={k:r/s for k,r in d.items()}
  assert np.isclose(sum(v.values()),1)
  h=1/sum(x*x for x in v.values());assert h>=.999 and h<=len(d)+1e-5
  n2[p,i]=(v,h,max(v.values()),s,t)
  for sp in v:members[p,sp].append(i)
  details.append([p,A.at[i,'rnd'],len(d),h,max(v.values()),s,t,row.get('unclassified',0),F.at[i,p]])
print('summary',len(n2),len(members))
z=pd.DataFrame(details,columns='function rnd contributors n2 top assigned raw unassigned fraction'.split())
print('closure',np.isclose(z.assigned+z.unassigned,z.raw,atol=1e-8,rtol=1e-4).mean(),(z.assigned>z.raw).sum())
gz(z.groupby(['function','rnd']).agg({'contributors':['size','median'],'n2':['mean','median'],'top':'median','assigned':'median','raw':'median','unassigned':'median'}).set_axis('n median_species mean_N2 median_N2 median_top median_assigned median_total median_unassigned'.split(),axis=1).reset_index(),'D06levels')
for gap,i1,j1 in spans(A.loc[I]):
 for p in F:
  k0=[];pats=[]
  for i,j in zip(i1,j1):
   if (p,i)not in n2 or (p,j)not in n2:continue
   x,h,m,a,t=n2[p,i];y,g,b,c,u=n2[p,j];keep=sum(min(val,y.get(n,0))for n,val in x.items())
   k0.append([g-h,b-m,np.log2(c/a),log(F.at[j,p])-log(F.at[i,p]),1-keep,(1-keep)if min(len(x),len(y))>=2 else np.nan])
   pats.append(A.at[i,'pat'])
  if not k0:continue
  v=np.array(k0)
  for j,key in enumerate(['N2','top','assigned_logratio','function','turnover','turnover2']):
   stats.append([gap,p,key,*ci(v[:,j],pats)])
  for a1 in [-1,0,1]:
   for a2 in [-1,0,1]:states.append([gap,p,a1,a2,((np.sign(v[:,0])==a1)&(np.sign(v[:,3])==a2)).sum()])
o=pd.DataFrame(stats,columns=['gap','function','quantity']+cc)
o.loc[(o.patients>=20)&~o.quantity.str.startswith('turnover'),'q']=o[(o.patients>=20)&~o.quantity.str.startswith('turnover')].groupby('quantity').p.transform(bh)
gz(o.drop(columns=[]),'D06')
gz(pd.DataFrame(states,columns=['gap','function','dN2','dF','n']),'D06joint')
pickle.dump((members,n2),open('share.pkl','wb'))
print('D06',o.groupby('quantity').q.agg(['size','min']))

