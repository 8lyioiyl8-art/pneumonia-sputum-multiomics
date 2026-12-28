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

from openpyxl import load_workbook
F=P/'02_RawData/_metadata'
from collections import Counter
def csv(n):return pd.read_csv(F/('P23_'+n+'_20261114_R1.csv'),dtype=str,keep_default_na=False)
L=lock()
A=pd.DataFrame([dict(adm=L['by'][i]['admission_id'],pat=L['by'][i]['patient_id'],rnd=L['rr'][L['by'][i]['analysis_round']],day=L['by'][i]['sample_time'][:10])for i in sorted(L['U'])])
def src(n):
 t=csv(n);return t[t.admission_id.isin(A.adm)].copy()
adm=src('admissions').sort_values('admission_time')
adm['pat']=adm.admission_id.map(A.set_index('adm').pat.to_dict())
cm=src('Comorbidities');dx=src('Diagnoses')
f=next(F.glob('*250*验收版*xlsx'))
assert sha(f)==csv('SourcesRules').iloc[0].source_sha256
wb=load_workbook(f,read_only=True,data_only=True)
assert sha(Path('out_A05terms.tsv.gz'))=='f0ed996ffe83d2e9c4cf0ba83defe3bf7c75d6398876288c798fbd408a336666'
terms=pd.read_csv('out_A05terms.tsv.gz',sep='\t',keep_default_na=False)
names=dict(enumerate(terms.comorbidity_text,2))
assert len(names)==250 and set(names.values())==set(cm.comorbidity_text)
cm['idx']=cm.comorbidity_text.map({v:k for k,v in names.items()})
from collections import defaultdict
def kv(x):
 return (str(x[0]).strip().lstrip('0'),pd.Timestamp(x[1]))
amap={(str(t.medical_record_id).strip().lstrip('0'),pd.Timestamp(t.admission_time)):t.admission_id for t in adm.itertuples()}
assert len(amap)==len(adm)==121
def workbook_rows(ws):
 for ix,r in enumerate(wb[ws].values,1):
  if ix<2 or not r[0] or not r[1]:continue
  code=amap.get(kv(r))
  if code:yield ix,code,r
rawcm=list(workbook_rows('基础疾病明细'))
rawdx=list(workbook_rows('诊断明细'))
def tidy(s):return str(s or '').strip().replace('\r','').replace(' ','')
def verify(rows,df,key,ix):
 a=Counter((ad,tidy(t[ix])) for i,ad,t in rows)
 b=Counter(zip(df.admission_id,df[key].map(tidy)))
 print(key,len(rows),len(df),sum((a-b).values()),sum((b-a).values()))
 return a==b
vcm=verify(rawcm,cm,'comorbidity_text',3);vdx=verify(rawdx,dx,'diagnosis_verbatim_zh',4)
print('zero set confirm',set(cm.admission_id)==set(ad for i,ad,r in rawcm))
assert set(cm.admission_id)==set(ad for i,ad,r in rawcm)
print('number of records',len(cm),len(dx))

print('verified')
for key,t in adm.iterrows():
 ad=t.admission_id;u=cm[cm.admission_id==ad]
 if not len(u) or set(u.idx).issubset(set(__import__('json').loads(__import__('pathlib').Path(__import__('os').environ['P23_PRIVATE_RULES']).read_text(encoding='utf-8'))['h02verify'])):
  dd=dx[dx.admission_id==ad];print('case',','.join(u.idx.astype(str))or'-', 'first',ad in adm.drop_duplicates('pat').admission_id.values,'adm', '|'.join(dd[dd.diagnosis_stage=='admission'].diagnosis_verbatim_zh)[:160])
print('main',len(list(workbook_rows('患者主表'))))

