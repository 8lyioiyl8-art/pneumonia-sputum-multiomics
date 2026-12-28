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

import warnings
warnings.filterwarnings('ignore')
md=pd.DataFrame(meta['pair_members'])
his=md[(md.membership=='纳入')&(md.modality=='宏基因组')]
print('FLOW',his.groupby('analysis_set').agg({'patient_id':'nunique','admission_id':'nunique','sample_id':'nunique'}).T.to_dict())
gz(his.groupby('analysis_set').agg({'patient_id':'nunique','admission_id':'nunique','sample_id':'nunique'}).reset_index(),'A01')
print('outside',[(by[i]['analysis_round'],by[i]['sample_type'])for i in set(tp)-set(U)])
tp={i:j for i,j in tp.items()if i in U}
cov=[]
for label,ix in [('MG',U),('throat',list(tp)),('function',I),('bothfunc',I.intersection(site(Y).dropna().index)),('plasma',pair.i),('plasmaF',I.intersection(pair.i))]:
 t=A.loc[ix]
 for v,r in [('all',t),*t.groupby('rnd')]:cov.append([label,v,len(r),r.adm.nunique(),r.pat.nunique(),sum(r.adm.value_counts()>=2),sum(r.adm.value_counts()==3)])
gz(pd.DataFrame(cov,columns=['type','round','n','adm','patients','repeat','complete']),'A03')
gz(A.groupby(['rnd','day0']).size().rename('n').reset_index(),'A02')
rec=[];evs=[];ds=[];cod={}
for site0,t in [('sputum',S),('pharynx',site(X))]:
 a=A.loc[t.index];tax=t.idxmax(axis=1);ties=t.eq(t.max(axis=1),axis=0).sum(1)
 seq=a.rename_axis("i").reset_index().pivot(index='adm',columns='rnd',values='i').dropna()
 for gap,i,j in spans(a):
  same=tax[i].values==tax[j].values
  one=(ties[i].values==1)&(ties[j].values==1)
  d=delta(SH if site0=='sputum' else site(pd.DataFrame({'Shannon':pd.Series(sh)})),i,j).values[:,0]
  br=np.array([braycurtis(v,w)for v,w in zip(t.loc[i].fillna(0).values,t.loc[j].fillna(0).values)])
  cod[site0,gap]=pd.Series(br,index=j)
  for tag,val in [('Shannon',d),('Bray',br),('switch_unique',np.where(one,(~same).astype(float),np.nan))]:
   rec.append([site0,gap,tag,*ci(val,a.loc[i,'pat'])])
  events=pd.DataFrame({'from':tax[i].values,'to':tax[j].values,'unique':one})
  evs.append(events.groupby(['from','to','unique']).size().reset_index(name='n').assign(site=site0,gap=gap))
 for tag in ['23','13']:
  val=cod[site0,tag].reindex(seq.R3).values-cod[site0,'12'].reindex(seq.R2).values
  rec.append([site0,tag+'-12','Bray',*ci(val,a.loc[seq.R3,'pat'])])
 tri=seq.apply(lambda col:col.map(tax));print('switch',site0,len(tri),sum(tri.nunique(axis=1)==1),sum(tri.R1.eq(tri.R3)&tri.R1.ne(tri.R2)),sum(ties>1))
gz(pd.concat(evs),'B05')
gz(pd.DataFrame(rec,columns=['site','gap','index']+cc),'B02')
pickle.dump(cod,open('bc.pkl','wb'))
for label,tt in [('B08',X),('C08',Y)]:
 sub=site(tt);st=tt.reindex(sub.index)
 aa=A.loc[st.index];recs=[]
 for g,i,j in spans(aa):
  x=delta(log(st),i,j);y=delta(log(sub),i,j);d=y-x
  gg=aa.loc[j,'pat'].values
  complete=aa.adm.value_counts()
  tr=aa.loc[j,'adm'].map(complete).eq(3).values
  for f in d.columns[d.notna().any()]:
   z=d[f].values;ok=np.isfinite(z)
   n=len(set(gg[ok]));test=ci(z,gg,n>=20)
   recs.append([f,g,x[f].values[ok].mean(),y[f].values[ok].mean(),np.nanmean(z[tr]),*[int((t.loc[ix,f].values[ok]>0).sum())for t in (st,sub)for ix in (i,j)],*test])
 o=pd.DataFrame(recs,columns=['id','gap','sputum','throat','complete','s0','s1','t0','t1']+cc)
 o['q']=np.nan;v=o.patients>=20;o.loc[v,'q']=bh(o.loc[v,'p'])
 print(label,len(o),v.sum(),(o.q<=.05).sum(),o.n.max())
 gz(o,label)
rec=[]
for g,i,j in spans(A.loc[I]):
 h=A.loc[i,'pat'].values;un=~pd.Index(h).duplicated()
 for k in F:
  x=F.loc[i,k].values;y=F.loc[j,k].values;gain=(x==0)&(y>0);lost=(x>0)&(y==0);pos=(x>0)&(y>0)
  n=(gain[un]|lost[un]).sum();p=binomtest(gain[un].sum(),n).pvalue if n else np.nan
  for key,v in [('det',gain*1.-lost),('pos',np.where(pos,np.log2(y/x),np.nan))]:
   rec.append([g,k,key,gain.sum(),lost.sum(),pos.sum(),(~(pos|gain|lost)).sum(),p,*ci(v,h)])
o=pd.DataFrame(rec,columns=['gap','id','type','gain','loss','both','none','exact']+cc)
o['q']=o.groupby('type').p.transform(bh);print('C07',o.groupby('type').q.apply(lambda s:(s<=.05).sum()).to_dict())
gz(o,'C07')

