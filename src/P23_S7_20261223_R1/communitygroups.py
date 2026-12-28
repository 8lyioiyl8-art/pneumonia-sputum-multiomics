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

from scipy.spatial.distance import pdist,squareform
from scipy.stats import f_oneway
d,drug,h=pickle.load(open('expos0.pkl','rb'))
g=first(A[A.rnd=='R1']);g=g.loc[g.index.intersection(d.dropna().index)]
stat=[]
rng=np.random.default_rng(20261223)
for name in d.columns:
 sel=d.loc[g.index,name]
 if min(sel.sum(),len(sel)-sel.sum())<10:continue
 b=g.copy();b['group']=sel
 ok=[]
 for _,t in b.groupby('sex'):
  w=t.groupby('group').age.agg(['min','max'])
  if len(w)==2:ok+=t.index[t.age.between(w['min'].max(),w['max'].min())].tolist()
 z=b.loc[ok];n=len(z)
 if min(z.group.sum(),n-z.group.sum())<10:
  stat.append([name,len(b),sel.sum(),len(z),z.group.sum()]+[np.nan]*5);continue
 dis=squareform(pdist(S.loc[ok].fillna(0).values,'braycurtis'))
 J=np.eye(n)-1/n;G=-J@(dis*dis)@J/2
 w,V=np.linalg.eigh(G);coord=V[:,w>0]*np.sqrt(w[w>0]);cent=pd.DataFrame(coord).groupby(z.group.values).transform('mean').values
 disp=np.linalg.norm(coord-cent,axis=1);group=z.group.values
 fp=f_oneway(disp[group==1],disp[group==0])
 cov=np.column_stack([np.ones(n),z.age,z.sex]);res=np.eye(n)-cov@np.linalg.pinv(cov);u=res@group;u=u/np.linalg.norm(u)
 H=res@G@res
 ss=u@H@u;obs=ss/(H.trace()-ss)
 arr=np.tile(np.arange(n),(9999,1))
 for _,ss0 in z.reset_index().groupby(['sex','batch']):
  ids=ss0.index.to_numpy();arr[:,ids]=ids[rng.random((9999,len(ids))).argsort(axis=1)]
 num=np.einsum('ij,ij->i',u[arr]@H,u[arr])
 tot=H.trace()-np.sum((np.linalg.qr(cov)[0].T[:,arr].transpose(0,1,2).reshape(-1,n)@H*np.linalg.qr(cov)[0].T[:,arr].reshape(-1,n)).sum(1).reshape(3,-1),axis=0)
 perm=num/(tot-num)
 stat.append([name,len(b),sel.sum(),n,group.sum(),fp.statistic,fp.pvalue,ss/H.trace(),(1+(perm>=obs).sum())/10000,len(np.unique(arr,axis=0))])
o=pd.DataFrame(stat,columns='condition known exposed shared shared_pos dispersion_F dispersion_p partial_R2 p unique_permutations'.split());o['q']=bh(o.p)
gz(o,'H02community')
print(o.to_string(index=False))
a=table(next(T.glob('P23_T1_MAIN*tsv')))
z=csv7('admissions');z=z[z.admission_id.isin(A.adm)]
print('rows',a.original_clinical_source_row.nunique(),z.source_excel_row.nunique(),len(set(a.original_clinical_source_row.astype(str))&set(z.source_excel_row)))
m=a.assign(sr=a.original_clinical_source_row.astype(str)).merge(z,left_on='sr',right_on='source_excel_row')
out=[]
for f in ['age_years','baseline_temperature','baseline_pulse','baseline_respiratory_rate','baseline_systolic_bp','baseline_spo2']:
 orig=pd.to_numeric(m[f+'_original_typed_json'],errors='coerce');new=pd.to_numeric(m[f],errors='coerce')
 out.append([f,len(m),orig.count(),new.count(),(orig.notna()&new.notna()&(orig!=new)).sum(),(orig.notna()&new.isna()).sum(),(orig.isna()&new.notna()).sum(),*orig.quantile([.25,.5,.75])])
print(out)
gz(pd.DataFrame(out,columns='variable records original structured discordant only_original only_structured q25 median q75'.split()),'A04audit')

