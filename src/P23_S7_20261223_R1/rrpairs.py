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
def loadset(n):return pd.read_csv(n,sep='\t',dtype={'x':str,'y':str},low_memory=False).query("source in ['D02_within','H10_first','H11_first']")
zset=loadset('out_H13.tsv.gz').reset_index(drop=True);zset['edge']=zset.index
oldnet=loadset('S7stable.tsv');zset=zset.merge(oldnet[['source','x','y','strict']],how='left',on=['source','x','y'],validate='1:1')
items=list(zset.itertuples())
def frame(z):
 if z.source=='D02_within':
  b=A.assign(x=log(S[z.x]),y=log(F[z.y]),obs=True).dropna(subset=['x','y'])
  return b[b.adm.duplicated(False)]
 x=F[z.x].gt(0).astype(float).where(F[z.x].notna()) if z.source=='H10_first' else SH.Shannon if z.x=='Shannon' else log(S[z.x])
 return first(A.assign(x=x,y=px.loc[z.y],obs=po.loc[z.y]).dropna(subset=['x','y']))
def test(z,b,covs=''):
 covs=covs.split()
 w=z.source=='D02_within'
 b=b.dropna(subset=covs) if covs else b
 if w:b=b[b.adm.duplicated(False)]
 ng=b.pat.nunique()
 if not ng:return [0,0,0,'empty']+[np.nan]*6
 u=b.x;v=[np.ones(len(b)),u,b.age,b.sex];k=ng
 if w:
  mu=u.groupby(b.adm).transform('mean');v[1]=u-mu;k=b.pat[(u-mu).abs()>1e-8].nunique()
  v.extend([mu,b.rnd.eq('R2'),b.rnd.eq('R3'),b.off])
 else:
  v.append(b.day0)
  if z.source=='H10_first':k=min(u.sum(),len(u)-u.sum())
 v.extend([b[i] for i in covs]);X=np.column_stack([q for j,q in enumerate(v) if j<2 or np.ptp(np.array(q,float))>0]).astype(float)
 st='ok' if ng>=max(20,5*(X.shape[1]-1)) and k>=10 else 'sparse'
 if any(b[j].nunique()<2 for j in covs):st='constant'
 try:r=fit(X,b.y.to_numpy(float)[:,None],b.pat.values,hc=not w)if st=='ok' else None
 except np.linalg.LinAlgError:r=None
 if st=='ok' and (r is None or not np.isfinite(r).all()):st='singular'
 return [len(b),ng,k,st]+(list(r[0]) if st=='ok' else [np.nan]*6)

import itertools
e=table('rr_H14.tsv')
assert (zset.source==e.source).all()
e=e[e.retain].copy()
s=e.source.eq('D02_within')
e['layer']=np.where(s,'within','first')
e['left']='species:'+e.x.astype(str)
e['right']=np.where(s,'function:','protein:')+e.y
e['sign']=np.sign(e.beta)
save(e,'rr_edges')
nodes=[]
for k,z in e.groupby('layer'):
 for j in ('left','right'):
  for name,r in z.groupby(j):
   nodes.append([k,name,len(r),r.patients.min(),r.patients.max()])
save(pd.DataFrame(nodes,columns='layer node degree min_pat max_pat'.split()),'rr_nodes')
print(e[~s][['x','y','beta','lower','upper','q','patients','name_x','protein']])
b={i:frame(items[i])for i in e.edge}
for i in b:
 if not items[i].source.startswith('D'):b[i]=b[i][b[i].obs.eq(True)]
ix={i:set(t.index) for i,t in b.items()}
bygroup=collections.defaultdict(list)
for z in e.itertuples():
 for n in (z.left,z.right):bygroup[n].append(z.edge)
comb=[(k,i,j) for k,l in bygroup.items() for i,j in itertools.combinations(l,2)]
print('pairs',len(comb))
def prep(q):
 k,i,j=q;cross=items[i].source!=items[j].source
 u=ix[i]&ix[j]
 if not cross and items[i].source.startswith('D'):
  ids=collections.Counter(A.at[v,'adm'] for v in u)
  u={v for v in u if ids[A.at[v,'adm']]>1}
 def get(t):
  return tuple(sorted((v for v in ix[t] if A.at[v,'adm'] in {A.at[w,'adm']for w in u}))) if cross and items[t].source.startswith('D') else tuple(sorted(u))
 return [k,i,j,cross,len(u),len(set(A.at[j,'adm'] for j in u)),len(set(A.at[j,'pat'] for j in u))],(i,get(i)),(j,get(j))
calls={};heads=[]
for q in comb:
 rec,v,w=prep(q)
 heads.append(rec+[calls.setdefault(v,len(calls)),calls.setdefault(w,len(calls))])
print('refits',len(calls))
def one(q):
 i,ids=q;z=items[i];r=test(z,b[i].loc[list(ids)],'hx med')
 return [r[1],r[3],r[4],r[4]*z.beta>0]
with Pool(nc)as pool:rr=pool.map(one,list(calls),chunksize=20)
rs=[h[:-2]+rr[h[-2]]+rr[h[-1]] for h in heads]
w=pd.DataFrame(rs,columns='node edge1 edge2 cross shared_samples admissions patients effective1 status1 beta1 match1 effective2 status2 beta2 match2'.split())
w['ok']=w.match1 & w.match2 & (w.effective1==w.effective2)
save(w,'rr_H15')
print(w.groupby('cross').ok.agg(['size','sum']))
print(w.status1.value_counts(),w.status2.value_counts())

