from pathlib import Path as P
import os,sys,shutil,json,csv,io,re,hashlib,datetime,zipfile,platform,locale,collections
assert os.environ['SLURM_JOB_ID']
w,o,k=map(lambda f:P(os.environ[f]),'WOK');s,j,e,v,h,u=[os.environ[f] for f in 'sjevhu']
def H(f):
 g=hashlib.sha256()
 with P(f).open('rb')as r:
  for t in iter(lambda:r.read(2097152),b''):g.update(t)
 return g.hexdigest()
def tab(f,ls):
 with P(f).open('x',encoding='utf-8-sig',newline='')as q:csv.writer(q,delimiter='\t',lineterminator='\n').writerows(ls)
def clone(root,paths,source=o,ro=True):
 out=[]
 for key in sorted(set(paths)):
  f=source/key;t=root/key;assert f.is_file()and not t.exists(),str(f)
  t.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,t)
  if ro:t.chmod(0o400)
  a0=H(f);assert H(t)==a0
  out.append([str(f),str(t.relative_to(w)),t.stat().st_size,a0,oct(f.stat().st_mode&511),oct(t.stat().st_mode&511)])
 return out
