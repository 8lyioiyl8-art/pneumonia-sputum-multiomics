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

from scipy.stats import spearmanr
out={}
order=table('91004order.tsv')
order.columns=['injection','name','type','order','batch']
order=order.set_index('name')
print(order.groupby(['batch','type']).size())
for mo in ['POS','NEG']:
 t=table(MD/('meta.data_'+mo.lower()+'_norm.tsv')).set_index('ID')
 def get(ext):
  li=pickle.load(open(mo+ext+'.pkl','rb'))
  df=pd.DataFrame(li[1:],columns=li[0]).set_index('ID')
  print(mo,ext,df.shape,df.index.is_unique,len(df.index.intersection(t.index)))
  return df[~df.index.duplicated(keep=False)].reindex(t.index)
 m=get('');u=get('_unfiltered');b=get('_unfiltered_filtered')
 print('counts',t.shape,t.index.is_unique,'raw extra',len(t.columns.difference(u.columns)), 'min',t.min().min())
 cm=pd.concat([cols(co,mo).assign(src=co)for co in ['91002','91004']])
 cm['name']=cm.column_name
 print('colmap',cm.name.isin(t.columns).sum(),cm[~cm.name.isin(t.columns)].name.head(2).to_list())
 print('Mismatches',np.isclose(t,m[t.columns].astype(float),rtol=1e-6,equal_nan=True).mean())
 print('map',cm.sample_id.isin(A.s).sum(),cm.name.nunique())
 assert set(cm.name)<=set(t) and len(cm)==343 and cm.name.is_unique
 sub=cm.set_index('name').join(order).reset_index()
 sub=sub.merge(A.reset_index(),how='left',left_on='sample_id',right_on='s')
 print('sub',sub.groupby(['batch','rnd']).size())
 save(sub.drop(columns=['alias_sources']),mo+'M01')

 ann=m.iloc[:,:17].copy()
 tag=(np.isclose(m['m/z'],u['m/z'],equal_nan=False)&np.isclose(m['RT [min]'],u['RT [min]'],equal_nan=False)&m['Reference Ion'].eq(u['Reference Ion']))
 ann['aligned']=tag
 evidence={}
 for k in [1,2]:
  jj=order.loc[order.batch==k]
  qc=jj[jj.type.str.upper()=='QC'].index;bl=jj[jj.type.str.upper()=='BLANK'].index
  sel=sub.loc[sub.batch==k];cc=sel.name
  orig=u[cc].astype(float);flt=b[cc].astype(float)
  ob=(orig>0)&(flt>0)
  obs=ob.astype(float);obs.loc[~tag]=np.nan
  v=t[cc].astype(float)
  z=t[qc].astype(float)
  cv=z.std(axis=1)/z.mean(axis=1)
  ranks=z.rank(axis=1)
  drift=ranks.T.corrwith(pd.Series(jj.loc[qc,'order'].values,index=qc).rank())
  blank=u[bl].astype(float).max(axis=1)/orig.where(orig>0).median(axis=1) if len(bl) else pd.Series(np.nan,index=t.index)
  nc=z.shape[1]//2
  ratio=z.iloc[:,nc:].median(axis=1)/z.iloc[:,:nc].median(axis=1)
  passed=tag&(cv<=.3)&(obs.mean(axis=1)>=.5)&(v.min(axis=1)>0)
  diag=pd.DataFrame(dict(real=obs.sum(axis=1),fraction=obs.mean(axis=1),qc=cv,rho=drift,blank=blank,qratio=ratio,pass0=passed,unchanged=(np.isclose(v,orig,rtol=1e-6)&ob).sum(axis=1)))
  print('MSTAT',mo,k,len(cc),len(qc),len(bl),int(tag.sum()),int(ob.sum().sum()),int(orig.isna().sum().sum()),int((orig==0).sum().sum()),int(diag.unchanged.sum()),int(passed.sum()),int((cv>.3).sum()),int((drift.abs()>=.6).sum()),int((blank>=.2).sum()),int((ratio.sub(1).abs()>.3).sum()))
  save(diag.reset_index(),mo+str(k)+'QC')
  evidence[k]=(diag,obs,v)
 print('both',sum(evidence[1][0].pass0 &evidence[2][0].pass0))
 save(ann.reset_index(),mo+'M03')
 out[mo]=(sub,ann,evidence)
pickle.dump(out,open('unifiedM.pkl','wb'))

