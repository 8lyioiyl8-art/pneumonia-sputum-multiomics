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

def rd(n):return table('out_'+n+'.tsv.gz')
u=rd('H13');u['x']=u.x.astype(str);u['y']=u.y.astype(str)
net=u[u.eligible].copy()
e=rd('H089');e=e[(e.q<=.05)&(e['mode']=='first')];print('labs',e.groupby('type').size().to_dict())
adm,fr,cm,labs,er,ab,cult=pickle.load(open('clin.pkl','rb'))
def quick(x,y,d,k,md,meas):
 a=d.loc[d.index.intersection(x.dropna().index).intersection(y.dropna().index)]
 if md=='first':a=first(a)
 else:a=a[a.adm.duplicated(False)]
 xx=x.loc[a.index];yy=y.loc[a.index];g=a.pat.values
 cols=[np.ones(len(a)),xx.values,a.age.values,a.sex.values]
 if md=='first':cols+=[a.day0.values]
 else:
  mu=xx.groupby(a.adm).transform('mean')
  cols[1]=(xx-mu).values;cols+=[mu.values,a.rnd.eq('R2').values,a.rnd.eq('R3').values,a.off.values]
 if k:cols+=[a.seq.values]
 if len(a)<5:return [len(a),a.pat.nunique(),0,np.nan,np.nan,0,0]
 B=np.column_stack([v for j,v in enumerate(cols)if j<2 or np.ptp(np.array(v,float))>0]).astype(float)
 good=meas.reindex(a.index).fillna(False).values.astype(bool);G=len(set(g[good]))
 def est(sel):
  if sel.sum()<=B.shape[1] or np.linalg.matrix_rank(B[sel])<B.shape[1]:return np.nan
  return np.linalg.lstsq(B[sel],yy.values[sel],rcond=None)[0][1]
 b=est(np.ones(len(a),bool));bm=est(good);glimit=max(20,5*(B.shape[1]-1))
 var=len(set(g[abs(B[:,1])>1e-9]))
 return [len(a),len(set(g)),G,b,bm,glimit,var]
def restore(z):
 s,md=z.source.split('_');k=int(s[-1]) if s.startswith(('E','H12'))else 0
 if s=='D02':return log(S[z.x]),log(F[z.y]),pd.Series(True,index=A.index),k,md
 if s.startswith('E'):
  a,r,v,ob=data[k];return log(S[z.x]if s.startswith('E03')else F[z.x]),v[z.y],ob[z.y],k,md
 if s.startswith('H12'):
  a,r,v,ob=data[k];return v[z.x],px.loc[z.y],(ob[z.x]*po.loc[z.y]),k,md
 if s=='H10':x=(F[z.x]>0).astype(float).where(F[z.x].notna())
 else:x=SH.Shannon if z.x=='Shannon'else log(S[z.x])
 return x,px.loc[z.y],po.loc[z.y],k,md
arr=list(net.itertuples())

from collections import Counter
rec=[]
for k in (1,2):
 a,r,v,ob=data[k]
 t=first(A.loc[pair.i].loc[A.loc[pair.i,'batch']==k])
 rec.append(v.loc[t.index].quantile(.75)-v.loc[t.index].quantile(.25))
d,drug,h=pickle.load(open('expos0.pkl','rb'))
co=pd.DataFrame({'diseases':d.sum(1,min_count=1),'meds':drug.sum(1,min_count=1)})
def batchcheck(j):
 z=arr[j];x,y,meas,k,md=restore(z)
 if z.source.startswith("H12"):x=x/rec[k-1][z.x]
 b=A.loc[x.dropna().index.intersection(y.dropna().index)]
 b=first(b)if md=='first'else b[b.adm.duplicated(False)]
 b=b.join(co)
 def estimate(b,c=0):
  if md=='within':b=b[b.adm.duplicated(False)]
  ix=b.index;u=x.loc[ix];l=y.loc[ix];ng=b.pat.nunique()
  vv=[np.ones(len(ix)),u,b.age,b.sex]
  if md=='within':
   mu=u.groupby(b.adm).transform('mean');vv[1]=u-mu;vv.extend([mu,b.rnd.eq('R2'),b.rnd.eq('R3'),b.off])
  else:vv.append(b.day0)
  if k:vv.append(b.seq)
  if c==1:vv=[vv[0],vv[1]]
  if c==2:vv.append(b.diseases)
  if c==3:vv.append(b.meds)
  if c==4 and not k:vv.append(b.batch)
  if ng<6:return [ng,np.nan,False]
  w=np.column_stack([q for m,q in enumerate(vv)if m<2 or np.ptp(np.array(q,float))>0]).astype(float)
  info=ng>=max(20,5*(w.shape[1]-1)) and (md!='within' or len(set(b.pat[abs(w[:,1])>1e-8]))>=10)
  if z.source=='H10_first':info=info and min(sum(u==0),sum(u==1))>=10
  if np.linalg.matrix_rank(w)<w.shape[1]:return [ng,np.nan,False]
  return [ng,np.linalg.lstsq(w,l.values,rcond=None)[0][1],info]
 out0=estimate(b);q0=estimate(b,1);ma=b.loc[meas.reindex(b.index).fillna(0)>0];q1=estimate(ma)
 subset=b.dropna(subset=['diseases','meds']);r0=estimate(subset);r1=estimate(subset,2);r2=estimate(subset,3)
 t=estimate(b,4)
 return [z.Index,*out0,q0[1],*q1,*r0,r1[1],r2[1],t[1]]
arr=list(net.itertuples())
with Pool(nc) as pool:
 tmp=pool.map(batchcheck,range(len(arr)),chunksize=20)
o=pd.DataFrame(tmp,columns='id ng primary supported crude measured_n measured measured_ok complete_cases complete_beta complete_ok history_adjust drug_adjust technical'.split()).set_index('id')
o=net[['x','y','source','beta','q']].join(o)
print('agree',np.isclose(o.beta,o.primary,rtol=1e-5,atol=1e-6).sum(),len(o))
o['sensitivity']=o.supported & o.measured_ok & o.complete_ok & (o.measured*o.beta>0)&(o.history_adjust*o.beta>0)&(o.drug_adjust*o.beta>0)&(o.technical*o.beta>0)
gz(o,'S7adjust')
z=rd('H14')
assert list(zip(z.source,z.x.astype(str),z.y.astype(str)))==list(zip(o.source,o.x.astype(str),o.y.astype(str)))
z['strict']=z.candidate & o.sensitivity.to_numpy()
print('strict',z.groupby('relation').strict.sum().to_dict())
gz(z,'S7strict')
zz=rd('H089')
print('wbc',zz[(zz.type=='H08S') & zz.lab.str.contains('Neutrophil|Lymphocyte|White blood cell count')][['lab','beta','patients']].values.tolist()[:15])

