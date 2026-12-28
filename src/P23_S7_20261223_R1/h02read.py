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

for n in ('基础疾病明细','诊断明细','患者主表'):
 head=next(wb[n].values)
 print(n,head[:13],[(i,k)for i,k in enumerate(head)if any(q in str(k)for q in ['病史','基础病','既往'])])
print('rules',[str(x)[:184]for x in wb['填写说明'].values if '基础病' in str(x)or '基础疾病' in str(x)][:4])
print('limits',cm.source_locator.iloc[0][-60:],cm.source_excel_row.iloc[0],dx.diagnosis_stage.unique(),adm.source_locator.iloc[0][-60:])
print('zero diag hist',dx[~dx.admission_id.isin(cm.admission_id)].diagnosis_verbatim_zh.value_counts().head(22).to_dict())
print('context fragments')
for a,t in cm.groupby('admission_id'):
 if set(t.idx)&set(__import__('json').loads(__import__('pathlib').Path(__import__('os').environ['P23_PRIVATE_RULES']).read_text(encoding='utf-8'))['h02read']):print(','.join(t.idx.astype(str)))
print('duration examples',cm.disease_duration_verbatim_zh.str.len().max())

