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
def agg(n,t):gz(pd.DataFrame(t),n)
def norm(x):
 if re.search('疑似|可能|待查|不详|否认|[？?]|待排',x) or x in ('药敏','结合','综合','咳痰','咳嗽'):return None
 for regex,c in [('^(原发性)?高血压','高血压'),('^(2型|Ⅱ型|II型)?糖尿病(病)?$','糖尿病'),('^冠心病|^冠状动脉粥样硬化性心脏病','冠心病'),('高脂血症|高血脂|血脂异常','血脂异常'),('慢性阻塞性肺疾病|慢阻肺','慢性阻塞性肺疾病'),('^(支气管)?哮喘','哮喘'),('脑梗死|脑梗塞','脑梗死'),('^反流性食管炎','反流性食管炎'),('前列腺增生','前列腺增生')]:
  if re.search(regex,x):return c
 return x.strip()
cm['dis']=cm.comorbidity_text.map(norm)
di=pd.crosstab(cm.admission_id,cm.dis).gt(0).astype(float).reindex(adm.admission_id)
h=di.reindex(fr.admission_id)
d=di.reindex(A.adm).set_axis(A.index)
startmap=ab.dropna(subset=['start']).groupby(['admission_id','drug']).start.min().unstack().reindex(A.adm).set_axis(A.index)
drug=pd.DataFrame(index=A.index)
for name,ss in startmap.items():
 known=A.adm.isin(er.admission_id)&~A.adm.isin(ab.loc[(ab.drug==name)&ab.start.isna(),'admission_id'])
 stamp=A.index.map(lambda i:by[i]['sample_time']).to_series(index=A.index).astype(str).str[11:19]
 ds=ss.fillna('9999-12-31T00:00:00')
 lesser=ds.str[:10]<A.day
 tied=ds.str[:10]==A.day
 precise=(stamp!='00:00:00')&(stamp.str.len()==8)&(ds.str[11:19]!='00:00:00')
 drug[name]=(lesser|(tied&precise&(ds.str[11:19]<=stamp))).astype(float).where(known&(~tied|precise))
def outcomes():
 yield 'S',SH,None
 yield 'X',log(S),None
 yield 'F',log(F),None
 for k,(a,r,v,ob)in data.items():
  yield 'M'+str(k),v.loc[:,a.rep],ob.loc[:,a.rep]

rec=[]
z=table(next(T.glob('P23_T1_MAIN*tsv')))
for cohort,df in [('first',fr),('all',adm)]:
 for name in ['age_years','baseline_temperature','baseline_pulse','baseline_respiratory_rate','baseline_systolic_bp','baseline_diastolic_bp','baseline_spo2']:
  raw=pd.to_numeric(df[name],errors='coerce');key=name+'_original_typed_json'
  zz=pd.to_numeric(z[key],errors='coerce')if key in z and cohort=='all' else None
  rec.append([cohort,name,len(df),raw.count(),*raw.quantile([.25,.5,.75]),zz.count()if zz is not None else None,sorted(zz.dropna())==sorted(raw.dropna()) if zz is not None else None])
 for name in ['sex','cough_verbatim_zh','fever_history_verbatim_zh','sputum_production_verbatim_zh','breathlessness_verbatim_zh']:
  for cat,n in df[name].value_counts().items():
   if len(str(cat))<=10:rec.append([cohort,name+'_'+cat,len(df),n]+[np.nan]*5)
gz(pd.DataFrame(rec,columns='cohort item total n p25 median p75 raw_n same_distribution'.split()),'A04')
print('hist',di.shape,h.notna().any(axis=1).sum(),h.sum().nlargest(14).to_dict())
gz(pd.DataFrame(dict(first=h.sum(),total=di.sum(),known=h.count(),record=di.count())).reset_index(),'A05')
xx=h.dropna().T@h.dropna();gz(xx.rename_axis('d1').rename_axis('d2',axis=1).stack().reset_index(name='n'),'A05joint')
gz(cm.groupby(['comorbidity_text','dis'],dropna=False).admission_id.nunique().reset_index(),'A05terms')
print('pcr',cult[cult.specimen_type=='sputum'].laboratory_test_name.unique()[:24])
print('med',drug.shape)
pickle.dump((d,drug,h),open("expos0.pkl","wb"))
rr=[];effects=[];feat=[]
for g in ['base','12','23','13']:
 if g=='base':i=j=A.index[A.rnd=='R1'].to_numpy()
 else:_,i,j=next(z for z in spans(A)if z[0]==g)
 for kind,mat in [('history',d),('drug',drug)]:
  if kind=='drug' and g=='base':continue
  for key in mat:
   if kind=='history' and mat[key].sum()<4:continue
   m=mat.loc[i,key].to_numpy();end=mat.loc[j,key].to_numpy()
   groups=m if kind=='history' else np.where(m==0,end,np.nan)
   pats=A.loc[i,'pat'].values
   gl=[len(set(pats[groups==n]))for n in [0,1]]
   rr.append([kind,g,key,*gl,sum(groups==0),sum(groups==1),sum(np.isnan(groups)),sum(m==1),sum(np.isnan(m)|np.isnan(end))])
   if min(gl)<10 or key=='unknown':continue
   for lab,t,ob in outcomes():
    base=t.reindex(i).values;post=t.reindex(j).values
    mask=np.isfinite(base+post)&np.isfinite(groups[:,None])
    ok=np.where(((mask&(groups[:,None]==1)).sum(0)>=10)&((mask&(groups[:,None]==0)).sum(0)>=10))[0]
    for col in ok:
     use=mask[:,col];ids=i[use];fin=j[use];b=A.loc[ids];p=b.pat.values;u=groups[use]
     n0,n1=[len(set(p[u==z]))for z in (0,1)]
     if min(n0,n1)<10:continue
     if ob is not None:
      real=ob.iloc[:,col].loc[ids].values*ob.iloc[:,col].loc[fin].values
      if real.mean()<.5 or any(real[u==z].sum()==0 for z in [0,1]):continue
     y=post[use,col] if g=='base' else post[use,col]-base[use,col]
     vals=[np.ones(len(u)),u,b.age.values,b.sex.values,b.day0.values if g=='base' else A.loc[fin,'day0'].values-b.day0.values]
     if lab.startswith('M'):vals.append(b.seq.values if g=='base' else A.loc[fin,'seq'].values-b.seq.values)
     if kind=='drug':
      vals.extend([base[use,col],(drug.loc[ids].drop(columns=key)==1).sum(axis=1).values])
     Z=np.array([r for n,r in enumerate(vals)if n<2 or np.ptp(r)>0]).T
     fit1=fit(Z,y[:,None],p)if len(set(p))>=max(20,5*(Z.shape[1]-1))else None
     effects.append([kind,g,key,lab,t.columns[col],n0,n1,y[u==0].mean(),y[u==1].mean(),*(fit1[0]if fit1 is not None else [np.nan]*6)])
df=pd.DataFrame(rr,columns='type gap exposure g0 g1 rows0 rows1 excluded start1 uncertain'.split())
gz(df,'H04');print('groups',df.query('g0>=10 and g1>=10')[['gap','exposure','g1']].values.tolist()[:48])
o=pd.DataFrame(effects,columns='type gap exposure level outcome g0 g1 mean0 mean1 beta se df lower upper p'.split())
o['family']=o.level.str[0]+np.where(o.gap=='base','base','delta')
o['q']=o.groupby(['type','family']).p.transform(bh)
gz(o,'H025')
print(o.groupby(['type','family']).q.agg(['size','min']))
pickle.dump((d,drug,h),open('expos.pkl','wb'))

