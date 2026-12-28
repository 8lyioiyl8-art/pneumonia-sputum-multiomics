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

import csv
from scipy.spatial.distance import pdist,squareform
from collections import Counter
df,y=pickle.load(open('ph.pkl','rb'));df=df[df.analysis_set.str.startswith('肺炎')]
df=df.rename(columns={'admission_id':'adm','patient_id':'pat','sample_time':'day'});df['rnd']=df.analysis_round.map(L['rr'])
print('unique',len(df.index.difference(X.index)))
pin=json.loads((D/'P23_R5_pins_70000003_SERVER_ONLY.json').read_bytes());print('pin',len(pin),sum(i.replace('-','_')in pin for i in df.index))
tr=Path(__import__('os').environ['P23_DATA_HOME'])/'base/databases/project_db/kraken2/k2_standard_20260626/ktaxonomy.tsv'
taxa={}
for row in tr.open():
 k,q,r,dep,n=(x.strip()for x in row.split('|',4));taxa[k]=q
def micro(k):
 for _ in range(100):
  if k in ('2','2157','10239','4751'):return True
  if k not in taxa or k=='1':return False
  k=taxa[k]
 return False
extra={};rc=[];libs=[]
for i in set(df.index)|set(U):
 lib=i.replace('-','_')
 if lib not in pin:continue
 _,z=pin[lib];p=Path(z['path']);assert sha(p)==z['sha256']
 a0={t['taxonomy_id']:float(t['new_est_reads'])for t in csv.DictReader(p.open(),delimiter='\t')if micro(t['taxonomy_id'])}
 tot=sum(a0.values());libs.append([i,tot]);
 if i in X.index:continue
 extra[i]={t:q/tot for t,q in a0.items()}
print('extra',len(extra))
ll=pd.DataFrame(libs,columns=['i','micro']);ll['site']=np.where(ll.i.isin(U),'sputum','pharynx')
ll['rnd']=ll.i.map({**A.rnd.to_dict(),**df.rnd.to_dict()})
gz(ll.groupby(['site','rnd']).micro.describe().reset_index(),'B01')
pickle.dump((extra,ll),open('brack.pkl','wb'))
xx=pd.concat([X,pd.DataFrame(extra).T])
ds=[];seq=[]
for site0,a in [('sputum',A),('pharynx',df.loc[df.index.intersection(xx.index)])]:
 t=xx.loc[a.index].fillna(0);h=-(t*np.log(t.where(t>0))).sum(1);rr=a.rename_axis('i').rename_axis("i").reset_index().pivot(index='adm',columns='rnd',values='i').dropna()
 ids=t.idxmax(axis=1);st=rr.apply(lambda x:x.map(ids));print('seq',site0,len(a),len(st),sum(st.nunique(axis=1)==1),sum(st.R1.eq(st.R3)&st.R1.ne(st.R2)))
 for rnd,sub in a.groupby('rnd'):
  v=h.loc[sub.index];ds.append([site0,rnd,'Shannon',*ci(v,sub.pat)])
  cnt=t.loc[sub.index].mean();dominant=ids.loc[sub.index].value_counts()
  for id0 in cnt.nlargest(80).index:seq.append([site0,rnd,id0,N.get(id0,'-'),len(sub),int((t.loc[sub.index,id0]>0).sum()),int(dominant.get(id0,0)),cnt[id0]])
 gaps={}
 for gap,i,j in spans(a):
  z=t.loc[i].values;b=t.loc[j].values;dist=np.abs(z-b).sum(1)/2
  gaps[gap]=pd.Series(dist,index=j)
  for name,v in [('Shannon',h[j].values-h[i].values),('Bray',dist),('switch',(ids.loc[i].values!=ids.loc[j].values)*1.)]:
   ds.append([site0,gap,name,*ci(v,a.loc[i,'pat'])])
 for name in ['23','13']:
  d0=gaps[name].reindex(rr.R3).values-gaps['12'].reindex(rr.R2).values
  ds.append([site0,name+'-12','Bray',*ci(d0,a.loc[rr.R3,'pat'])])
  first0=~a.loc[rr.R3].sort_values('day').pat.duplicated();sel=first0.reindex(rr.R3).values
  ds.append([site0,name+'-12','BrayFirst',*ci(d0[sel],a.loc[rr.R3,'pat'].values[sel])])
 dist=squareform(pdist(t.values,'braycurtis'));mat=np.eye(len(t))-1/len(t);eig,v=np.linalg.eigh(-.5*mat@(dist*dist)@mat)
 for j in [1,2,3]:
  val=v[:,-j]*np.sqrt(eig[-j]);rc.append([site0,j,eig[-j]/eig[eig>0].sum(),eig[eig<0].sum(),*pd.Series(val,index=t.index).groupby(a.rnd).mean().tolist()])
gz(pd.DataFrame(ds,columns=['site','gap','index']+cc),'B03')
gz(pd.DataFrame(seq,columns='site rnd id name n present dominant mean'.split()),'B04')
gz(pd.DataFrame(rc,columns='site axis positive_share negative_mass R1 R2 R3'.split()),'B03pcoa')

