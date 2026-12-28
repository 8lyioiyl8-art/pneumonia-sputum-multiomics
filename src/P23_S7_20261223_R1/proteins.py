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

assert sha(Path('QP.zip'))=='c18abe4f5a5ce27a474cd918febe041dadbe750b7b2e2af850feaee0072473f7'
assert hashlib.sha256(q.read('protein_raw.xls')).hexdigest()=='b8f28241e74f980f10b0e84e5ac99de780108e7c86c66e3b43bcbbc1a96d990f'
x=table(q.open('protein_raw.xls'));y=table(q.open('process_protein.xls'));u=table(q.open('report.pg_matrix.tsv'))
def canon(t):
 return ';'.join(sorted(set(re.sub(r'^sp\|([^|]+)\|.+$',r'\1',x.strip())for x in str(t).split(';'))))
for t in (x,y,u): t.index=t.iloc[:,0].map(canon)
print('index',[(len(t),t.index.is_unique,str(t.index[0])[:90]) for t in (x,y,u)],len(x.index.intersection(u.index)))
cl=[c for c in x.columns if c.startswith('X_')];qc=[c for c in x.columns if 'QC'in c]
print('samples',len(cl),qc,'pg missing',set(cl)-set(u.columns))
pk=pd.concat([cols(code,'PROTEIN').assign(src=code)for code in ['91001','91003']])
pk['col']=pk.column_name.str.replace('\\','/',regex=False).str.split('/').str[-1].str.replace('(?i)\\.raw$','',regex=True)
print(len(pk),pk.col.isin(cl).sum(),pk[~pk.col.isin(cl)].col.head(2).tolist())
print('anno',list(x.columns[-12:]))

for k,rows in meta.items():
 if isinstance(rows,list) and rows and isinstance(rows[0],dict):
  print('FIELDS',k,len(rows),list(rows[0])[:19])
  if 'sample_id' in rows[0]:
   t=pd.DataFrame(rows)
   print('matches',t.sample_id.isin(pk.sample_id).sum(),t.loc[t.sample_id.isin(pk.sample_id),'sample_id'].nunique())
   save(t[t.sample_id.isin(pk.sample_id)],'pmap_'+k)
for f in (P/'02_RawData/_metadata').glob('*审核版*xlsx'):
 print(f.name,pd.ExcelFile(f).sheet_names[:8])
print('annos',x.Protein_ID.head(2).tolist(),u['Protein.Group'].head(2).tolist())
save(pk,'P02cols')
xu=x.loc[:,cl].astype(float);yu=y.loc[:,cl].astype(float)
print('value range',np.nanmin(xu),np.nanmax(xu),xu.isna().sum().sum())
assert x.index.is_unique and y.index.is_unique and len(cl)==142
print('coherence',np.isclose(xu,yu.reindex(x.index),equal_nan=True).mean())
pdX=np.log2(xu.where(xu>0))
up=u[~u.index.duplicated(keep=False)].reindex(x.index)[cl]
obs=(up>0).astype(float);obs.loc[~x.index.isin(u[~u.index.duplicated(keep=False)].index)]=np.nan
info=x[['Protein_ID','Gene_Name','Protein_Description','GO_annotation','pathway_annotation','Reactome_annotation']].copy()
info['identified']=obs.notna().any(axis=1)
info['n_obs']=obs.sum(axis=1,min_count=1)
info['coverage']=info.n_obs/142
for group in sorted(set(re.sub('[0-9]$','',k) for k in qc)):
 a=x[[k for k in qc if k.startswith(group)]].astype(float)
 info['cv'+group]=a.std(axis=1)/a.mean(axis=1)
info['immunity']=info.fillna('').astype(str).agg(' '.join,axis=1).str.contains(r'\b(?:immune|immunity|inflamm\w*|cytokine|chemokine|interleukin|interferon|complement|immunoglobulin|neutrophil|leukocyte|macrophage|lymphocyte|antigen|innate|acute.phase|toll.like|lipopolysaccharide)\b',case=False)
print('obs',obs.sum().sum(),info.identified.sum(),info.immunity.sum(),info.coverage.ge(.5).sum(),info.filter(like='cv').median().to_dict())
save(info,'P03')
pickle.dump((pk,pdX,obs,info),open('P2.pkl','wb'))

