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

def out(df,n):df.to_csv('fx_'+n+'.tsv',sep='\t',index=False,float_format='%.10g')
def fdr(o,by):
 o['q']=o.groupby(by,dropna=False).p.transform(lambda p:bh(p,int(p.notna().sum())))
 return o
def mat(x,v):
 return pd.DataFrame({k:{j:t[v] for (p,j),t in []} for k in []})
h,co,firstids=pickle.load(open('fxh2_private.pkl','rb'))
_,n2=pickle.load(open('share.pkl','rb'))
def mk(v):
 z=collections.defaultdict(dict)
 for (p,i),t in n2.items():z[p][i]=t[v]
 return pd.DataFrame(z).reindex(index=U,columns=F.columns)
S=S.loc[:,S.count()>=5]
MATS={'Shannon':SH,'species':log(S),'pathway':log(F),'N2':mk(1),'top':mk(2)}
def design(values):
 b=np.vstack([np.ones(len(values[0])),*values]).T.astype(float)
 return b[:,[k for k in range(b.shape[1])if k<2 or np.ptp(b[:,k])>1e-9]]
def nums(z):
 return [z.pat[z.x==k].nunique()for k in (0,1)]
def overlap(z):
 ok=[]
 for _,t in z.groupby('sex'):
  w=t.groupby('x').age.agg(['min','max'])
  if len(w)==2:ok+=t.index[t.age.between(w['min'].max(),w['max'].min())].tolist()
 return z.loc[ok]
def step(v):
 for gap,i,j in [('R1',A.index[A.rnd=='R1'].to_numpy(),A.index[A.rnd=='R1'].to_numpy()),*spans(A)]:
  z=A.loc[i].copy();z['last']=j;z['days']=z.day0 if gap=='R1' else A.loc[j,'day0'].values-z.day0
  if v!='all':z=z[z.adm.isin(firstids)]
  yield gap,z
def data_blocks(z,gap):
 for lv,t in MATS.items():
  a=t.loc[z.index].values;b=t.loc[z['last']].values
  yield lv,t.columns,a,b if gap=='R1' else b-a

from scipy.stats import fisher_exact
from itertools import combinations
adm,fr,cm,labs,er,ab,cult=pickle.load(open('clin.pkl','rb'))
_,drug,_=pickle.load(open('expos0.pkl','rb'))
assert A.index.equals(drug.index)
ab['stop']=ab.original_normalized_stop_JSON.map(json.loads)
ab['long']=ab['原字段_医嘱类型_JSON'].map(json.loads).eq('长期')
stat=[];eff=[];descr=[];risk=[];keys=[];time=[];reg=[];profile=[];pairs=[];ind=[];cover=[]
curb=pd.to_numeric(adm.set_index('admission_id').baseline_curb65_recorded,errors='coerce')
a2p=A.set_index('adm').pat.to_dict()
ab['pt']=ab.admission_id.map(a2p)
print('ab',len(ab),ab.pt.nunique(),ab.admission_id.nunique(),len(drug.columns),list(drug))

orig=ab['原字段_入院日期时间_JSON'].map(json.loads).astype(str)
start=ab['原字段_开嘱时间_JSON'].map(json.loads).astype(str)
print('formats',orig.str.replace(r'\d','d',regex=True).value_counts().head(),start.str.replace(r'\d','d',regex=True).value_counts().head())
def days(s):return pd.to_datetime(s.str[:10],errors='coerce')
a=days(ab.admission_id.map(adm.set_index('admission_id').admission_time))
st=days(ab.start);end=days(ab.stop);ori=days(orig)
a1=A.adm.map(adm.set_index('admission_id').admission_time)

dd=ab.assign(before=st<a,ended=end<a,after=st>=a).groupby('admission_id')[['before','ended','after']].sum()
bad=set(dd[dd.ended>0].index)
print('date review',len(bad), (dd.after==0).sum(),int((end<a).sum()),int((st<a).sum()),len(set(ab.pt[end<a])))
out(dd.groupby(['before','ended','after']).size().reset_index(name='admissions'),'H05_dateAudit')
print('severity',curb.count())
active=pd.DataFrame(np.nan,index=drug.index,columns=drug.columns)
for gap,b in step('all'):
 print('period',gap,flush=True)
 pre=drug.loc[b.index];post=drug.loc[b['last']].set_axis(b.index)
 ac=active.loc[b.index];bc=active.loc[b['last']].set_axis(b.index)
 new=(pre==0)&(post==1)
 if gap!='R1':
  for i in b.index:
   if ac.loc[i].isna().any()or bc.loc[i].isna().any():state='uncertain'
   else:
    aa1=set(ac.columns[ac.loc[i]==1]);bb1=set(bc.columns[bc.loc[i]==1])
    state='none' if not aa1|bb1 else 'start' if not aa1 else 'stop' if not bb1 else 'same' if aa1==bb1 else 'add' if aa1<bb1 else 'reduce' if bb1<aa1 else 'switch'
   reg.append([gap,state,int((ac.loc[i]==1).sum()),int((bc.loc[i]==1).sum()),int(new.loc[i].sum())])
 for k in drug:
  x=pre[k];y=post[k]
  st=pd.Series(np.select([x==1,(x==0)&(y==1),(x==0)&(y==0)],['prior','new','none'],default='uncertain'),index=b.index)
  oc=new.drop(columns=k).sum(axis=1)
  unc=((pre.isna()|((pre==0)&post.isna())).drop(columns=k)).any(axis=1)
  z=b.assign(state=st,other=oc,base=(pre.drop(columns=k)==1).sum(axis=1),severity=b.adm.map(curb),unc=unc)

  for state in ['prior','new','none','uncertain']:
   q=z[z.state==state];time.append([gap,k,state,len(q),q.adm.isin(bad).sum(),q[~q.adm.isin(bad)].pat.nunique()])
  for exposed in (['prior'] if gap=='R1' else ['new','prior']):
   if k=='unknown':continue
   w=z[z.state.isin([exposed,'none'])].copy();w['x']=w.state.eq(exposed).astype(float)
   if min(nums(w))<5:continue
   for mode in (['allPairs','noDateConflict','excludeCrossover','severityAvailable'] if exposed=='new'else ['noDateConflict']):
    u=w
    if mode=='noDateConflict':u=first(w[~w.adm.isin(bad)])
    if mode=='excludeCrossover':u=first(w[w.groupby('pat').x.transform('nunique')==1])
    if mode=='severityAvailable':u=first(w.dropna(subset=['severity']))
    n0,n1=nums(u);pref=[gap,k,exposed,mode]
    keys.append(pref+[len(u),u.pat.nunique(),n0,n1,u.adm.isin(bad).sum()])
    if min(n0,n1)<5:continue
    for lv,ks,base,yy in data_blocks(u,gap):
     if lv in ('N2','top'):continue
     valid=np.isfinite(yy)
     thr=5 if exposed=='new'else 10
     ii=np.where((valid[u.x==0].sum(0)>=thr)&(valid[u.x==1].sum(0)>=thr))[0]
     for j in ii:
      take=valid[:,j];r=u[take];a0=base[take,j];v=yy[take,j];g=r.x.to_numpy();p=r.pat.to_numpy()
      if min(nums(r))<thr:continue
      lo=v[g==0];hi=v[g==1]
      vals=[g,r.days]
      if gap!='R1':vals+=[a0]
      if exposed=='prior':vals+=[r.age,r.sex]
      if lv=='Shannon' or min(nums(r))>=10:vals+=[r.base]
      if lv=='Shannon' and gap!='R1':vals+=[r.other]
      if mode=='severityAvailable':vals+=[r.severity]
      mat=design(vals)
      fit1=fit(mat,v[:,None],p,hc=mode!='allPairs') if r.pat.nunique()>=max(10,5*(mat.shape[1]-1))else None
      est=fit1[0]if fit1 is not None else [np.nan]*6
      eff.append(pref+[lv,ks[j],N.get(ks[j],'')if lv=='species'else '',len(r),r.pat.nunique(),*nums(r),lo.mean(),hi.mean(),*est])
pref='period drug exposure mode '
out(pd.DataFrame(time,columns='period drug status admissions preEnd remaining_people'.split()),'H05_conflict')
out(pd.DataFrame(keys,columns=(pref+'rows people n0 n1 preEnd').split()),'H05_repeatN')
o=pd.DataFrame(eff,columns=(pref+'level id species rows people n0 n1 mean0 mean1 beta se df lo hi p').split())
o['family']=np.where(o.period=='R1','initial','change')
out(fdr(o,['family','exposure','mode','level']),'H05_repeat')
print(o.query('level=="Shannon" and exposure=="new"').to_string(index=False))

