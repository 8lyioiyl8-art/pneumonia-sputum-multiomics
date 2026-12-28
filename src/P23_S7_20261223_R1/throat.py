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

import csv
md=pd.DataFrame(meta['pair_members']);df=md[md.membership.eq('纳入')&md.analysis_set.isin(['HDZ咽拭子参照','肺炎咽拭子至少1轮'])].drop_duplicates('detection_id')
ad=pd.DataFrame(meta['admissions'])
print('META',df.shape,df.groupby('analysis_set').analysis_round.value_counts().to_dict(),ad.fixed_group.value_counts().to_dict())
df=df.merge(ad[['admission_id','age_years','sex','admission_time']],on='admission_id',how='left').set_index('detection_id')
print('AGE',df.groupby('analysis_set').age_years.count(),df.sex.value_counts().to_dict(),df.age_years.astype(str).str.len().value_counts().to_dict())
df['day0']=(pd.to_datetime(df.sample_time.str[:10],errors='coerce')-pd.to_datetime(df.admission_time.str[:10],errors='coerce')).dt.days
print('day',df.day0.value_counts().head(10).to_dict())
f=R.parent/'PHASE_THREE_PROJECT_ANALYSIS_20261202_R1/HUMANN_NATIVE_ZERO_REJOIN_20261203_R1/results/70000001/MG_PATHWAYS/matrix.tsv'
feat=table('out_functions.tsv').id.to_list()
with f.open()as fh:
 rr=csv.reader(fh,delimiter='\t');h=next(rr);mp={i:c for i,c in enumerate(h) if c in df.index}
 y={r[0].split(':')[0]:{n:r[j]for j,n in mp.items()} for r in rr if '|'not in r[0] and r[0].split(':')[0]in feat}
y=pd.DataFrame(y).apply(pd.to_numeric,errors='coerce')
print('Y',y.shape,y.dropna().shape,df.loc[y.dropna().index].analysis_set.value_counts().to_dict())
pickle.dump((df,y),open('ph.pkl','wb'))
print('profiles',list(pd.DataFrame(meta['detections']).groupby(['sample_type','modality']).size().items())[:10])
for name in ['n201','link02','den01','gene01']:
 z=zipfile.ZipFile(D/('P23_R77_'+name+'.zip'));print(name,z.namelist()[:14])
def ot(n,t):
 z=zread(n);return table(z.open(next(s for s in z.namelist()if s.endswith(t+'.tsv'))))
for n,t in [('review01','25_ledger'),('chem01','17_roles'),('audit01','25_review'),('detail01','21_transition'),('attrib01','15_members'),('support02','25_complete')]:
 w=ot(n,t);print(t,list(w.columns)[:18])
 if 'family'in w:print(w.family.value_counts().index.tolist()[:15])
 gz(w,'historic_'+n+'_'+t)

