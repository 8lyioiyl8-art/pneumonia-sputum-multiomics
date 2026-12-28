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


import gzip

def rd(n):return table('rr_'+n+'.tsv')
e=rd('edges');lb=rd('labulous');lb['layer']='first';lb['source']='H08F';lb['sign']=np.sign(lb.beta)
e=pd.concat([e,lb],ignore_index=True)
assert e.edge.is_unique
e=e[['edge','source','layer','left','right','name_x','protein','beta','lower','upper','p','q','patients','sign']]
save(e,'rr_network')
nodes=pd.concat([e.rename(columns={s:'node'})[['edge','node','layer','patients']]for s in ['left','right']])
save(nodes.groupby(['node','layer']).agg(degree=('edge','size'),min_pat=('patients','min'),max_pat=('patients','max')).reset_index(),'rr_network_nodes')
print('edges',e.groupby('source').size(),'nodes',nodes.groupby('layer').node.nunique())
b=rd('BCD');print('both',b[(b.sp_q<.05)&(b.fn_q<.05)][['name_x','y','gap','sp_effect','sp_q','fn_effect','fn_q','beta','q','patients','retain','MAGpeople']].to_string(index=False))
print('diff',b[b.retain&(b.sp_q<.05)&(b.fn_q<.05)].shape)
print('names',b.loc[b.y.isin(['PWY-6609','PWY-7208','PWY-7220','PWY-7222'])].y.unique())
print(table('out_functions.tsv')[lambda t:t.id.isin(['PWY-6609','PWY-7208','PWY-7220','PWY-7222'])].to_string(index=False))
print('timing',rd('timing').query("scenario=='dated' and subset=='all'").groupby('gap').n1.max())
w=rd('H13')
r=w.query("model=='new'").merge(w.query("model=='old'"),on='edge')
print('oldvsnew',r.groupby('source_x').apply(lambda s:pd.Series({'valid':((s.status_x=='ok')&(s.status_y=='ok')).sum(),'consistent':(s.beta_x*s.beta_y>0).sum()})))
j=rd('H14')
print('q',rd('E01_rxn').query("previous=='no_equation'").version.value_counts())
print('H08',rd('labs').query("model=='base'").groupby(['failed','flipped']).size().head())
print('H05 positive',rd('H05_36').query("set=='sensitivity'")[['n0','n1']].describe())
print('wbc',table("out_H07audit.tsv.gz").head(3).to_string(index=False))
print('histo',len(table('fx_H02_terms.tsv')))
with open('rrlist.json')as f:plan=json.load(f)
for k in ['A04','A05','P04','H07','H10','C06','B04','D06']:print(k,plan[k][3][:185])
print('c07',table('out_C07.tsv.gz').groupby('type').q.apply(lambda a:(a.notna().sum(),a.lt(.05).sum())))

