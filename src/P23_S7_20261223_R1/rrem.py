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
g=table('fx_E01_reaction_review.tsv')
rx=set(g[g.gap=='no_equation'].reaction)

ref=pickle.load(open('rrref.pkl','rb'))
rinfo=g.fillna('').copy();p=table('fx_E01_identity.tsv').fillna('')
links=table('fx_E01_membership.tsv')
rinfo['version']='4.5';rinfo['type']='MetaCyc';rinfo['names']=rinfo.equation
def ok(q):return 'metacycM:'in q[2] and re.search(r'\s+(<=>|-->|<--|=>|=)\s+',q[2])
allv=[];new=[]
for r in sorted(rx):
 j=rinfo.reaction.eq(r)
 for rec in ref.get(r,[]):allv.append([r,*rec[:4]])
 variants=sorted(ref.get(r,[]),reverse=True)
 choose=next((q for q in variants if ok(q)),next((q for q in variants if q[0].startswith('3.')and ' = 'in q[2]),None))
 if not choose:
  rinfo.loc[j,['type','version']]=['ID only','SolCyc'];continue
 v,c,eq,nm=choose[:4]
 hd='MetaCyc ID / MNX equation' if v.startswith('3.')else 'MetaCyc'
 left,direction,right=re.split(r'\s+(<=>|-->|<--|=>|=)\s+',eq)
 rinfo.loc[j,['mnxr','equation','arrow','names','type','version']]=[c,eq,direction,nm,hd,v]
 for side,term in [('left',left),('right',right)]:
  for a in re.findall(r'(MNXM\d+)' if v.startswith('3.')else r'metacycM:([^@\s]+)',term):
   new.append([r,v,side,direction,a])
save(pd.DataFrame(allv,columns='reaction version mnxr eq names'.split()),'rr_E01_versions')
print('versions',rinfo.version.value_counts(),len(new))
parts=table('fx_E01_participants.tsv').fillna('');parts['version']='4.5'
miss=set(x[4]for x in new if not x[1].startswith('3.'))
ids=collections.defaultdict(set)
for l in gzip.open('fx_mnx_chem_xref.tsv.gz','rt'):
 if l.startswith('metacyc.compound:'):
  c,m,*_=l.rstrip().split('\t')
  if c.split(':')[1] in miss and m not in ('BIOMASS','EMPTY'):ids[c.split(':')[1]].add(m)
newp=[]
for v in ('4.5','3.2','3.0'):
 keys=set.union(set(),*ids.values()) if v=='4.5' else set(t[4] for t in new if t[1]==v)
 if not keys:continue
 fp='fx_mnx_chem_prop.tsv.gz' if v=='4.5' else 'rr_ref_'+v.replace('.','')+'_chem_prop.gz'
 chem={}
 for l in gzip.open(fp,'rt'):
  row=l.rstrip('\n').split('\t')
  if row[0]in keys:chem[row[0]]=[row[1],row[7],row[3],row[2]] if v=='4.5' else [row[1],row[8]if len(row)>8 else '',row[2],row[7]if len(row)>7 else '']
 for r,v1,side,arrow,k in new:
  if (v=='4.5' and v1.startswith('4.'))or v==v1:
   found=ids[k]if v=='4.5'else {k}
   for m in sorted(found or {''}):
    newp.append([r,k,side,arrow,m,*chem.get(m,['','','','']),len(found),v1])
parts=pd.concat([parts,pd.DataFrame(newp,columns=parts.columns)],ignore_index=True).drop_duplicates()
save(parts,'rr_E01_parts')
rinfo['listed']=rinfo.reaction.map(parts.groupby('reaction').size()).fillna(0)
rinfo['keys']=rinfo.reaction.map(parts[parts.key.str.len()==27].groupby('reaction').size()).fillna(0)
rinfo=rinfo.rename(columns={'gap':'previous','participants':'previous_participants','resolved':'previous_resolved'})
save(rinfo,'rr_E01_rxn');save(rinfo[rinfo.reaction.isin(rx)],'rr_E01_51')
print('equations',rinfo.equation.ne('').sum(),rinfo.query('listed==0').reaction.tolist()[:6])
a=p[p['InChI Key'].str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]')].copy();a['stem']=a['InChI Key'].str[:-1]
b=parts[parts.key.str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]')].copy();b['stem']=b.key.str[:-1]
u=a.merge(b,on='stem',suffixes=['','_ref']).merge(links.drop_duplicates(['reaction','pathway']),on='reaction')
u['tier']=np.select([~u.aligned|u.match.isin(['conflict','ambiguous'])|u.choices.ne(1),'dummy'==u.key,u['InChI Key'].eq(u.key)],['review','none','exact'],default='proton_only')
u['tier']=np.where(u['KEGG ID'].ne('') & u.match.eq('id_check_form') & ~u.apply(lambda t:t.mnx in t.mids.split(','),axis=1)&u.version.str.startswith('4.'),'review',u.tier)
u['archive']=u.version.ne('4.5')
u['role']=np.where(u.arrow.isin(['-->','=>','<--']),np.where((u.side=='left')==(u.arrow=='<--'),'product','substrate'),'participant')
u=u[['ID','Name','InChI Key','key','tier','version','archive','reaction','pathway','optional','mnx','metacyc_compound','side','arrow','role','name','choices']].drop_duplicates()
save(u,'rr_E01_links')
for typ in ('exact','proton_only','review'):
 v=u[u.tier.eq(typ)];print(typ,len(v),v[['ID','reaction','pathway']].nunique().to_dict())
 p[typ]=p.ID.map(v.groupby('ID').reaction.nunique()).fillna(0).astype(int)
p['classification']=np.select([p.exact.gt(0),p.proton_only.gt(0),p.review.gt(0)|p.result.ne('no_link')],['exact','proton_only','review'],default='no_link')
print('peak',p.classification.value_counts(),pd.crosstab(p.result,p.classification))
print('archive',u[u.archive].groupby('tier').ID.nunique())
save(p,'rr_E01_features')
print('pwy missing',links[links.reaction.isin(set(rinfo.loc[rinfo.equation=='','reaction']))].pathway.unique())

