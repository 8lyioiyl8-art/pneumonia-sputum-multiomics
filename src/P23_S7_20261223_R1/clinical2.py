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

md=pd.DataFrame(meta['pair_members'])
print('members',list(md),len(meta['admissions']),len(meta['memberships']))
print('visits',A.groupby(['rnd','day0']).size().to_dict(),A.pat.nunique(),A.adm.nunique())
ad=csv7('admissions');ad=ad[ad.admission_id.isin(A.adm)].sort_values('admission_time')
print('ad',len(ad),ad.patient_id.nunique(),ad.columns[-18:].tolist(),ad.baseline_temperature.value_counts().head().to_dict())
ad['pt']=ad.admission_id.map(A.set_index('adm').pat.to_dict());fr=ad.drop_duplicates('pt')
cm=csv7('Comorbidities');cm=cm[cm.admission_id.isin(A.adm)]
print('cm',cm.admission_id.nunique(),cm[cm.admission_id.isin(fr.admission_id)].admission_id.nunique(),cm.comorbidity_text.value_counts().head(50).to_dict())
save(cm.groupby('comorbidity_text').admission_id.nunique().reset_index(),'internalCM')
lab=csv7('Laboratory');lab=lab[lab.admission_id.isin(A.adm)].copy()
lab['day']=lab.specimen_collection_time.str[:10]
lab['pt']=lab.admission_id.map(A.set_index('adm').pat.to_dict())
lab['name']=lab.laboratory_test_name.str.strip()+'|'+lab.laboratory_unit.str.strip()+'|'+lab.specimen_type.str.strip()
lab['num']=pd.to_numeric(lab.laboratory_result_verbatim,errors='coerce')
match=lab.merge(A.reset_index(),left_on=['admission_id','day'],right_on=['adm','day'])
print('labs',len(lab),lab.name.nunique(),len(match),match.name.nunique(),match.name.value_counts().head(10).to_dict())
valid=match[(match.laboratory_unit!='')&(match.specimen_type!='')&match.num.notna()&(match.laboratory_test_name!='')].sort_values(['specimen_collection_time','source_excel_row'])
b=valid.drop_duplicates(['i','name']).pivot(index='i',columns='name',values='num')
print('valid',b.shape,(b.notna().groupby(A.pat).max().sum()>=20).sum())
stats=lab.groupby('name').agg(n=('pt','size'),patients=('pt','nunique'),adm=('admission_id','nunique'),numeric=('num','count'))
stats['same']=match.groupby('name').pt.nunique()
stats['use']=b.notna().groupby(A.pat).max().sum()
stats['rep']=(b.notna().groupby(A.adm).sum()>1).groupby(A.set_index('adm').pat.to_dict()).max().sum()
gz(stats.fillna(0).reset_index(),'A07')
ep=P.parent/'P4/03_Results/Tables/P405_R2_final_executed_record_original_literal_source_adapter_20261206_R1.tsv'
er=pd.read_csv(ep,dtype=str,sep="\t",keep_default_na=False);er=er[er.admission_id.isin(A.adm)]
print('er',len(er),er.columns.tolist()[:25])
ab=er[er.original_systemic_antibacterial_JSON.map(json.loads)==True].copy()
ab['drug']=ab.original_drug_class_JSON.map(json.loads).astype(str);ab['start']=ab.original_normalized_start_JSON.map(json.loads)
print('therapy',ab.groupby('drug').admission_id.nunique().to_dict(),ab.start.astype(str).str.len().value_counts().to_dict(),A.index.map(lambda i:len(by[i]['sample_time'])).value_counts().to_dict())
cult=lab[(lab.laboratory_test_name=='Routine culture and identification')|lab.laboratory_panel_verbatim_zh.str.contains('病原.*核酸|呼吸.*核酸')]
print('culture',cult.groupby(['specimen_type','laboratory_panel_verbatim_zh']).size().head(18).to_dict(),cult.laboratory_result_verbatim.value_counts().head(20).to_dict())
pickle.dump((ad,fr,cm,b,er,ab,cult),open('clin.pkl','wb'))

