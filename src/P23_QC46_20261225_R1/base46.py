from pathlib import Path
import sys,os
assert os.getenv('SLURM_JOB_ID')
prev=Path('../P23_QC3_20261224_R1')
svdir=Path('../P23_SV_20261225_R1')
exec((prev/'P23_QC3_20261224_R1_check.py').read_text().split("print('shapes'")[0])
def out(x,name):
 pd.DataFrame(x).to_csv('results/'+name+'.tsv',index=False,sep='\t',float_format='%.12g',na_rep='NA')
Path('results').mkdir(exist_ok=True)

old=Path('../P23_QC45_20261225_R1')
ss=rd(old/'results/allcheck.tsv').set_index('ID')
assert list(ss.index)==list(nm.index)
uu=pd.DataFrame(np.load(old/'early.npy'),index=ss.index,columns=nm.columns)
def matrices(stage):
 with zipfile.ZipFile("matrix.zip") as z:
  dfs=[]
  for mo in ['pos','neg']:
   name,=[s for s in z.namelist() if s.endswith('/'+mo+'/normalized_by_'+stage+'.csv')]
   b=z.read(name)
   df=pd.read_csv(io.BytesIO(b),float_precision='round_trip',index_col=0)
   assert df.columns.is_unique and df.index.is_unique and list(df.columns)==list(nm.columns)
   assert list(df.index)==list(rd(N[['pos','neg'].index(mo)]).ID)
   assert np.isfinite(df.values).all() and df.values.min()>0
   dfs.append(df)
 return pd.concat(dfs).loc[nm.index,nm.columns]
pre=matrices('none');post=matrices('SERRF')
def logv(z):return np.log10(z.loc[:,ids.name].T.set_axis(v.index))[v.columns]
preV=logv(pre);postV=logv(post)
print("check",np.max(abs(postV-v).values),np.max(abs(logv(nm)-v).values),sha(N[0]),sha(N[1]))
assert np.allclose(logv(nm),v,atol=1e-8,rtol=0)
preV.to_pickle('noneV.pkl');postV.to_pickle('afterV.pkl')
