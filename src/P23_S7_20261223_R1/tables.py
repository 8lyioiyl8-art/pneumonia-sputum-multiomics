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

def pack(n,files):
 rows=[]
 with zipfile.ZipFile(n+'.zip','x',zipfile.ZIP_DEFLATED,compresslevel=2)as z:
  for f in sorted(files):
   h=sha(f);z.write(f,f.name)
   rows.append(f.name+'\t'+str(f.stat().st_size)+'\t'+h)
  z.writestr('sha256.tsv','file\tbytes\tsha256\n'+'\n'.join(rows)+'\n')
 with zipfile.ZipFile(n+'.zip')as z:assert z.testzip()is None
 with open(n+'.zip','rb') as f:print(n,len(rows),Path(f.name).stat().st_size,hashlib.file_digest(f,'sha256').hexdigest())

import gzip
skip='A04audit A05terms M03_1 M03_2 Msummary H07reconcile registry leads historic_attrib01_15_members'.split()
files=[f for f in W.glob('out_*tsv*')if f.name[4:].split('.')[0]not in skip]
assert Path('out_H14nodes.tsv.gz')in [Path(f.name)for f in files]
with zipfile.ZipFile('tables7.zip','x',zipfile.ZIP_DEFLATED,compresslevel=4)as z:
 rows=[]
 for f in sorted(files):
  s=(gzip.open(f,'rb').read() if f.name.endswith('.gz')else f.read_bytes())
  name=f.name[4:].split('.')[0]+'.tsv'
  if name=='A01.tsv':s=s.replace(b'patient_id\tadmission_id\tsample_id',b'patients\tadmissions\tsamples',1)
  col=s.split(b'\n')[0].decode('utf-8-sig').split('\t')
  if set(col)&set('patient_id admission_id sample_id sample_time medical_record_id source_row_id detection_id'.split()):print("held",name);continue
  s=b'\xef\xbb\xbf'+s
  z.writestr(name,s)
  rows.append([name,str(s.count(b'\n')-1),hashlib.sha256(s).hexdigest()])
 for f in ['brief.json','brief3.json']:
  z.write(f,'Word/'+f)
 z.writestr('index.tsv','file\tline_count_minus_header\tsha256\n'+'\n'.join('\t'.join(r)for r in rows))
 z.writestr('README.txt',('P23 第七部分 R1 分析结果。以Word中的定义和判读范围为准。热图或网络尚未制作。\n表以制表符分隔，UTF-8。按文件名中的项目号检索。historic、prior开头为复用原件。A04以A04verified的逐次匹配为准。C03的observed取0为交付处理表，1为仅实测；qrep为批内代表峰，qjoint为跨批合并校正分母，不是合并估计。D02时段差以D02delta统一校正为准。H14候选仅供审阅，非机制或独立验证。H05仅描述。\nmainindex按模型层次列计数。candidates含各模型前列和通过校正项，D02时段差另表。高维全矩阵在服务器同目录full7.zip。npz内names与y为行列名，est最后一维为系数、标准误、自由度、95%下限、95%上限及P。valid为布尔资格，false一律不作正式估计。real为实测计数，n、g和var为观察数、人数与支持人数。means为重复模型均值项。对应q_文件为校正值。support1、2为痰液与血浆双实测支持。\n').encode('utf-8-sig'))
with zipfile.ZipFile('tables7.zip')as z:assert z.testzip()is None
print('tables7',len(rows),sha(Path('tables7.zip')),Path('tables7.zip').stat().st_size)
pack('code7',list(W.glob('*.py')))

