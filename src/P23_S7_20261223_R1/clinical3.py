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
def runone(q):
 name,mode,mat,y,obs,ids,tech,grp=q
 a=A.loc[ids]
 ix=mat.index.intersection(ids)
 z=mat.loc[ix].values;ok=np.isfinite(z)
 a=A.loc[ix[ok]];x=z[ok]
 if len(x)<20:return 
 if mode=='first':
  f=first(a);x=pd.Series(x,index=a.index).loc[f.index].values;a=f
 if mode=='within':
  w=a.adm.duplicated(False).values;a=a[w];x=x[w]
 if len(a)<20:return
 g=a.pat.values;G=len(set(g));ac=a.adm.values
 if G<20:return
 binary=grp=='det'
 if binary:
  ff=first(a);j=pd.Series(x,index=a.index).loc[ff.index]
  if min((j>0).sum(),(j==0).sum())<10:return
 var=G;mu=None
 cols=[np.ones(len(x)),x,a.age.values,a.sex.values]
 if mode=='within':
  mu=pd.Series(x).groupby(ac).transform('mean').values
  cols[1]=x-mu;var=len(set(g[abs(x-mu)>1e-10]))
  if var<10:return
  cols+=[mu,a.rnd.eq('R2').values,a.rnd.eq('R3').values,a.off.values]
 else:cols+=[a.day0.values]
 if tech:cols+=[a.seq.values]
 B=np.column_stack([v for j,v in enumerate(cols) if j<2 or np.ptp(np.asarray(v,dtype=float))>1e-10]).astype(float)
 if G<5*(B.shape[1]-1):return
 yi=y.loc[a.index].values
 yy=fit(B,yi,g,hc=mode=='first')
 if yy is None:return
 obs1=obs.loc[a.index].values
 valid=(obs1.mean(axis=0)>=.5)
 if binary:valid&=(obs1[x==1].sum(0)>0)&(obs1[x==0].sum(0)>0)
 if mode=='within':
  for h in set(a.rnd):valid&=obs1[a.rnd==h].sum(0)>0
 m=np.broadcast_to(np.nan,(len(yy),6)) if mu is None else fit(B,yi,g,pos=4,hc=False)
 return name,len(a),G,var,yy,m,obs1.sum(0),valid
def work(n):
 return runone((n,mode,mat[n],outcome,mask,ids,tech,grp))
def calc(label,inmat,y,obs=None,k=0,types=['first','within'],group='',tech0=False,subset=None):
 global mode,mat,outcome,mask,ids,tech,grp
 mat=inmat;tech=(k>0 or tech0);grp=group
 ix=y.dropna(how='any').index.intersection(inmat.index)
 if subset is not None:ix=ix.intersection(subset)
 ids=ix.tolist();outcome=y.loc[ix];mask=obs.loc[ix] if obs is not None else pd.DataFrame(1.,index=ix,columns=y.columns)
 keys=list(mat.columns[mat.loc[ix].notna().sum()>=20]);print('start',label,len(keys),len(ix),len(y.columns))
 for mode in types:
  found=[]
  with Pool(nc) as pool:
   for r in pool.imap(work,keys,chunksize=18):
    if r is not None:found.append(r)
  if not found:print(label,mode,'none');continue
  key=label+'_'+mode;names,nn,g,var,fit0,avg,real,valid=map(np.asarray,zip(*found))
  np.savez(key+'.npz',names=names.astype(str),y=y.columns.values.astype(str),n=nn,g=g,var=var,est=fit0,means=avg if mode=='within' else [],real=real.astype('int16'),valid=valid)
  print('DONE',key,len(found),valid.sum(),np.isfinite(fit0[:,:,5][valid]).sum(),flush=True)

adm,fr,cm,labs,er,ab,cult=pickle.load(open('clin.pkl','rb'))
pcr=cult.laboratory_test_name.str.endswith(' DNA')|cult.laboratory_panel_verbatim_zh.str.contains('核酸')
cult['assay']=np.where(pcr,'PCR','culture')
cult['target']=cult.laboratory_test_name.str.replace(' DNA','',regex=False)
pats={'肺炎克雷伯':'Klebsiella pneumoniae','金黄色葡萄球':'Staphylococcus aureus','铜绿假单胞':'Pseudomonas aeruginosa','大肠埃希':'Escherichia coli','流感嗜血':'Haemophilus influenzae','嗜麦芽':'Stenotrophomonas maltophilia','白色念珠':'Candida albicans','鲍曼不动':'Acinetobacter complex','肺炎链球':'Streptococcus pneumoniae','阴沟肠杆':'Enterobacter cloacae complex'}
cult['res']=cult.laboratory_result_verbatim.map(lambda v:';'.join(w for k,w in pats.items()if k in v))
cult['pos']=np.where(pcr,cult.laboratory_result_verbatim.str.contains('阳性'),cult.res.ne(''))
cult['has']=cult.laboratory_result_verbatim.ne('')
cult['orderid']=cult.admission_id+'_'+cult.laboratory_report_id
fday=A.groupby('adm').day.min()
rec=[]
for label,tt in [('all',cult),('first_stay',cult[cult.admission_id.isin(fr.admission_id)]),('day_first',cult[cult.day==cult.admission_id.map(fday)])]:
 for a,r in tt.groupby(['assay','specimen_type','target']):
  rec.append([label,*a,len(r),r.pt.nunique(),r.admission_id.nunique(),r.orderid.nunique(),r.has.sum(),r.pos.sum(),r[r.pos].pt.nunique()])
gz(pd.DataFrame(rec,columns='scope assay specimen test rows patients admissions reports results positive positive_people'.split()),'A06')
s=cult[cult.specimen_type=='sputum'].merge(A.reset_index(),left_on=['admission_id','day'],right_on=['adm','day'])
r=[]
for _,v in s.iterrows():
 for name in [v.target] if v.assay=='PCR' else v.res.split(';'):
  if not name:continue
  keys=[x for x in N if N[x]==name]
  t=X.loc[v.i,keys[0]] if len(keys)==1 else np.nan
  r.append([v.assay,name,v.pos,v.pat,v.i,t,(X.loc[v.i]>t).sum()+1 if pd.notna(t) else np.nan])
o=pd.DataFrame(r,columns='method target positive pat i abundance rank0'.split())
res=o.groupby(['method','target','positive']).agg(rows=('pat','size'),patients=('pat','nunique'),samples=('i','nunique'),matched=('abundance','count'),median=('abundance','median'),mean=('abundance','mean'),rank=('rank0','median'))
print(res.to_string()[:1700])
gz(res.reset_index(),'H06')
dc=pickle.load(open('dist.pkl','rb'));bc=pickle.load(open('bc.pkl','rb'))
res=[];full=[]
for (k,mo,gap),v in dc.items():
 _,i,j=next(q for q in spans(A)if q[0]==gap)
 for layer,u in [('species',bc['sputum',gap]),('function',pd.Series([braycurtis(a,b) if np.isfinite(a+b).all() else np.nan for a,b in zip(F.loc[i].values,F.loc[j].values)],index=j))]:
  df=pd.DataFrame(dict(x=u,y=v,interval=pd.Series(A.loc[j,'day0'].values-A.loc[i,'day0'].values,index=j),order=pd.Series(A.loc[j,'seq'].values-A.loc[i,'seq'].values,index=j))).dropna()
  full.append(df.assign(batch=k,mode=mo,layer=layer,gap=gap))
def relation(gap,df):
 a=A.loc[df.index];z=np.column_stack([np.ones(len(df)),df.x,df.interval,a.age,a.sex,df.order,pd.get_dummies(df.gap,drop_first=True,dtype=float)]).astype(float)
 z=z[:,np.r_[True,np.ptp(z[:,1:],axis=0)>0]]
 r=fit(z,df[['y']].values,a.pat.values)if a.pat.nunique()>=5*(z.shape[1]-1) else None
 res.append([*key,gap,len(df),a.pat.nunique(),df.x.median(),df.y.median(),*(r[0]if r is not None else [np.nan]*6)])
for key,df in pd.concat(full).groupby(['batch','mode','layer']):
 for gap,r0 in df.groupby('gap'):relation(gap,r0)
 relation('pooled',df);relation('adjacent',df[df.gap!='13'])
o=pd.DataFrame(res,columns='batch mode layer gap n patients median_x median_y beta se df lower upper p'.split())
o['q']=o.groupby('gap').p.transform(bh);gz(o,'E02')
print('E02',len(o),o.q.min())
print('pairfields',list(meta['samples'][0]),list(meta['admissions'][0]))
print('clinical',len(fr),fr.sex.value_counts().to_dict())
print('tbase',len(X),len(Y))

