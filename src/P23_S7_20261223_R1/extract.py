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

import openpyxl
print('meta',[(k,len(v),list(v[0])[:21]) for k,v in meta.items() if isinstance(v,list) and v and isinstance(v[0],dict)][:10])
for k in ['91001','91003','91004']:
 try:
  cs=cols(k,'POS' if k.endswith('2493') else 'PROTEIN')
  print(k,len(cs),cs.columns.tolist(),cs.notna().sum().to_dict())
 except Exception as ex:print(ex)
print('protein examples',list(L['H'])[:30])
for code in ('91002','91004'):
 f=M.parents[1]/('ASSAY'+code)/'Report'
 f=f/('pubs' if code.endswith('2493') else '')/'sampleinfo.xlsx'
 print(f)
 t=pd.read_excel(f,engine='openpyxl')
 save(t,code+'order');print(t.shape,t.columns.tolist())

from concurrent.futures import ThreadPoolExecutor
import multiprocessing as mp
def sheets(param):
 mode,ext=param
 f=M/('metabolomics_merge_data_raw'+ext+'.xlsx')
 sh=openpyxl.load_workbook(f,read_only=True,data_only=True)
 ws=sh.worksheets[int(mode=='NEG')]
 known=set(table(MD/('meta.data_'+mode.lower()+'_norm.tsv')).ID)
 t=[]
 for j,rr in enumerate(ws.values):
  if j<2 or rr[0] in known:t.append(rr)
 print(mode,ext,ws.title,len(t),str(t[0][:19])[:180],str(t[1][:3]))
 pickle.dump(t,open(mode+ext+'.pkl','wb'))
with mp.Pool(4) as pool:pool.map(sheets,[(mo,ex) for mo in ['POS','NEG']for ex in ['','_unfiltered','_unfiltered_filtered']])

