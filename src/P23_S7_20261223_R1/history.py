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

def oldtab(n,t):
 z=zread(n);f=next(p for p in z.namelist() if p.endswith(t+'.tsv'))
 return table(z.open(f))
for name in ['audit01','gene01','detail01','inventory02','review01','synth01','mags01','attrib01','labs01','community01','clinical01','support02']:
 z=zread(name)
 for f in z.namelist():
  if not f.endswith('.tsv'):continue
  t=table(z.open(f));key=Path(f).stem
  if key in ['16_joint_genes','12_hits','12_profile','14_cross','12_pathways','12_MAG','16_reactions','17_chemical','12_families','00_primary','20_baseline','16_pairs','14_native','12_assignment','01_micro','01_history','09_site','04_all','25_review','16_annotation','15_retention']:
   print(name,key,len(t),','.join(t.columns)[:310])
  if key in ['04_all','20_baseline','08_functions','08_rank','01_demographics','01_micro','02_coverage','21_classes','10_summary','10_together','11_boot','12_quality','14_summary','15_summary','20_R1','25_summary','09_compare','03_dist','models','20_groups','21_groups','09_site','01_labs']:
   gz(t,'historic_'+name+'_'+key)
t=[]
for patt in ['P2301_SPECIES_*figure_source.tsv','P2301_70000002_*all_results*.tsv','P2302_*all_registered_results.tsv']:
 for f in sorted(T.glob(patt)):
  u=table(f);u['source']=f.name.split('_')[1]+'_'+f.name.split('_')[2]
  o=u[['source','analysis_set','feature_identity','hypothesis_id','result_status','effect','p','q','ci_lower','ci_upper','effective_n','fdr_family','nonestimable_reason','family_size']].copy()
  print('old',f.name[:25],len(u),o.p.notna().sum(),(pd.to_numeric(o.q,errors='coerce')<=.05).sum(),o.fdr_family.nunique(),o.feature_identity.iloc[0][:75])
  t.append(o)
gz(pd.concat(t),'B06_C05')
for k,(a,r,v,ob)in data.items():
 rows=[]
 for mo in ['POS','NEG']:
  code=['','91002','91004'][k];b=table(R/f'MATRIX_BUNDLE_ASSAY{code}_CURRENT/product/{mo}_annotations.tsv')
  d=a[a['mode']==mo].reset_index()
  c=b.merge(d,on=['InChI Key','Reference Ion','Formula'],suffixes=['_old','_new'])
  c=c[c['InChI Key'].str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]',na=False)]
  c['ppm']=(c['m/z_new']-c['m/z_old'])/c['m/z_old']*1e6;c['dRT']=c['RT [min]_new']-c['RT [min]_old']
  rows.append(b[['ID','Name','feature_id','source_row']].merge(c[['feature_id','ID_new','ppm','dRT']],how='left').assign(mode=mo))
 gz(pd.concat(rows),'M03_'+str(k))
z=table(next(T.glob('P23_T1_MAIN*tsv')))
print('orig',len(z),z.baseline_curb65_recorded_original_typed_json.value_counts().head(4).to_dict(),list(z.age_years_original_typed_json[:1]))

