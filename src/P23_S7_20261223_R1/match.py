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

pk,px,obs,info=pickle.load(open('P2.pkl','rb'))
samp=pd.concat([pd.DataFrame(json.loads((R.parent/('PORTFOLIO_FORMAL_METADATA_20261203_R1/'+proj+'/metadata.json')).read_bytes())['samples'])for proj in ['studyA','studyB','studyC']])
samp=samp[samp.sample_id.isin(pk.sample_id)]
print('sample matched',samp.sample_id.nunique(),samp.groupby('sample_id').admission_id.nunique().max(),samp.groupby('sample_id').sample_time.nunique().max())
assert samp.groupby('sample_id').admission_id.nunique().max()<=1 and samp.groupby('sample_id').sample_time.nunique().max()<=1
samp=samp.drop_duplicates('sample_id')
pk=pk.merge(samp[['sample_id','patient_id','admission_id','sample_time']],on='sample_id',how='left',validate='1:1')
pk['day']=pk.sample_time.astype(str).str[:10]
pk=pk.rename(columns=dict(admission_id='adm',patient_id='pat'))
print('col',pk.col.isin(px.columns).sum(),pk['adm'].isin(A.adm).sum(),pk.groupby('src').adm.count().to_dict())
print('same admission',pk[pk.adm.isin(A.adm)].groupby('src').size().to_dict())
pair=pk.merge(A.reset_index(),on=['adm','pat','day'])
print('same day',len(pair),pair.pat.nunique(),pair.adm.nunique(),pair['col'].nunique(),pair.groupby('src').size().to_dict(),pair.rnd.value_counts().to_dict())

assert pk.adm.isin(A.adm).sum()==118 and pair.col.is_unique and pair.i.is_unique
print('cohort mismatch',pair[['adm','pat']].duplicated().sum())
print('masks',info.loc[~info.identified,'Protein_ID'].head(3).tolist(),info.loc[info.Gene_Name.isin(['C3','LBP','CRP']),'n_obs'].to_dict())
info['jointreal']=obs[pair.col].sum(axis=1,min_count=1)
info['eligible']=info.immunity & info.identified & (info.jointreal>=len(pair)*.5)
print('prot',info.eligible.sum(),len(pair),pair.pat.nunique(),pair.adm.nunique(),pair.groupby('src').pat.nunique().to_dict())
print('cross',[(k,len(set(pair.i)&set(m)),len(m))for k,m in L['H'].items() if k.startswith('ASSAY')])
save(info,'P05');save(pair.drop(columns='alias_sources'),'P04')
pickle.dump((pair,px[pair.col].set_axis(pair.i,axis=1),obs[pair.col].set_axis(pair.i,axis=1),info),open('unifiedP.pkl','wb'))

