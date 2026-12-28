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

o=table('91004order.tsv');oo=table('91002order.tsv')
print('orders',len(o),len(oo),o.iloc[:,0].nunique(),[len(set(oo.iloc[:,j])&set(o.iloc[:,1]))for j in range(3)],o.iloc[:,1].nunique())
print(o.groupby(['batch',pd.cut(o['order']/o.groupby('batch').order.transform('max'),[0,.333,.667,1],include_lowest=True),'分组']).size().loc[lambda s:s>0].head(25))
print('QC',o[o['分组'].str.upper()=='QC'].groupby('batch').order.agg(['min','max']))
pair,px,obs,info=pickle.load(open('unifiedP.pkl','rb'))
print('P',info.index.str.contains(';').sum(),info.loc[info.Gene_Name.isin(['C3','CRP','LBP']),['eligible','jointreal']])
print('protein fields',list(table(q.open('protein_raw.xls')))[:18])
assert len(pair)==107 and px.shape==(5097,107)
p=pair.sort_values('day').drop_duplicates('pat')
pp=info.copy()
for a,df in pair.groupby('src'):pp['obs'+a]=obs[df.i].mean(axis=1)
pp['first']=obs[p.i].mean(axis=1)
pp['primary']=pp.eligible & (pp['first']>=.5)& (pp.filter(regex='^obs20').min(axis=1)>0)
print('P primary',pp.primary.sum(),pp[pp.primary].index.str.contains(';').sum())
save(pp.reset_index(drop=True),'out_P05')
ms=pickle.load(open('unifiedM.pkl','rb'))
data={};rec=[]
for k in (1,2):
 t=[];vv=[];xx=[]
 for mo,(sub,ann,e) in ms.items():
  d,ob,v=e[k];r=sub.loc[(sub.batch==k)&sub.i.notna()].set_index('i').sort_index()
  assert len(r)==[0,172,168][k] and r.index.is_unique and v.min().min()>0
  v=np.log10(v[r.name].T.set_axis(r.index));ob=ob[r.name].T.set_axis(r.index)
  t.append(ann.join(d).assign(mode=mo,batch=k,core=ob.mean(),p80=ob.mean()>=.8))
  vv.append(v);xx.append(ob)
 a=pd.concat(t);v=pd.concat(vv,axis=1);ob=pd.concat(xx,axis=1)
 assert a.index.is_unique and not v.isna().any().any()
 a['key']=a['InChI Key'].where(a['InChI Key'].str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]',na=False),pd.Series(a.index,index=a.index))
 a['ok']=a.pass0 & (a.core>=.5)
 a['flag']=(a.rho.abs()>=.6)|(abs(a.qratio-1)>.3)|(a.blank>=.2)
 a['rep']=a.index.isin(a[a.ok].sort_values(['flag','core','qc','Total score'],ascending=[True,False,True,False]).drop_duplicates('key').index)
 for l,h in ('12','23','13'):
  b=r.reset_index().pivot(index='adm',columns='rnd',values='i')[['R'+l,'R'+h]].dropna()
  i,j=b.values.T
  delta=r.loc[j,'order'].values-r.loc[i,'order'].values
  a['meas'+l+h]=(ob.loc[i].values*ob.loc[j].values).sum(axis=0)
  rec.append((k,l+h,len(j),int((delta>0).sum()),int((delta<0).sum()),int((delta==0).sum()),np.median(delta),np.median((pd.to_datetime(r.loc[j,'day']).values-pd.to_datetime(r.loc[i,'day']).values)/np.timedelta64(1,'D'))))
 print('M',k,a.ok.sum(),a.rep.sum(),(a.rep &~a.flag).sum(),(a.rep & a.p80).sum(),a.loc[a.rep].key.str.len().eq(27).sum(),a.loc[a.rep].core.median(),a[a.rep].filter(regex='meas').median().tolist())
 save(a.reset_index(),'out_M08_'+str(k))
 data[k]=(a,r,v,ob)
print('paired',rec)
save(pd.DataFrame(rec,columns='batch gap n forward reverse tie order_diff day_diff'.split()),'out_M06')
assert set(data[1][1].adm).isdisjoint(data[2][1].adm)
pickle.dump((data,pp),open('gate.pkl','wb'))
print('gate',sha(Path('gate.pkl')))

