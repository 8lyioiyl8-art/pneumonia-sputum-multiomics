from pathlib import Path
import os,sys,zipfile,io
assert os.getenv('SLURM_JOB_ID')
os.umask(0o077)
E=Path.cwd().parent/'P23_S8_20261223_R1'
code=(E/'P23_S8_matched_R1.py').read_text()
exec(code.split('data=[]')[0].replace("Path('freeze.json')","(E/'freeze.json')").replace("loadp('private_","loadp(E/'private_"))
dest=Path('res');dest.mkdir(exist_ok=True)
def save(frame,name):
 x=pd.DataFrame(frame)
 x.to_csv(dest/(name+'.tsv'),sep='\t',index=False,float_format='%.12g',na_rep='NA')
 return x
def reg(rr,name,groups=['family']):
 w=pd.DataFrame(rr)
 if 'p'in w:w['q']=w.groupby(groups,dropna=False).p.transform(bh)
 return save(w,name)
zf=zipfile.ZipFile(next(Path().glob('*R9.zip')))
def old(n):
 z=next(z for z in zf.namelist() if Path(z).name.split('.')[0]==n)
 return pd.read_csv(zf.open(z),sep='\t',low_memory=False,compression='gzip' if z.endswith('.gz') else None)
AA='Acinetobacter baumannii';CC='Corynebacterium striatum'
pid={k:i+1 for i,k in enumerate(A.pat.unique())}
eid={k:i+1 for i,k in enumerate(A.adm.unique())}
