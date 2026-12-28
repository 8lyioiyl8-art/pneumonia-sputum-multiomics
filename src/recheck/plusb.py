exec(open('native.py').read().split('prefix=sys.argv')[0])
dest=w/('plus'+os.environ['SLURM_JOB_ID']);dest.mkdir()
import gzip
xx=[['new','old','records','source_hash','result_hash','same_decoded','same_sorted','canonical_new','canonical_old']]
for part,nm,outs in [(e,'P23_S8_close_R1',['out_permutation.tsv.gz','out_all_labs.tsv.gz']),(j,'P23_pool_Echeck_R2',['out_E02check.tsv.gz']),(v,'triplecheck',['res/F03_triples.tsv'])]:
 pid=os.fork()
 if pid==0:
  try:
   os.chdir(root/part);sys.addaudithook(safe);sys.path.insert(0,str(P.cwd()))
   rd=P.read_text
   def resolved(self,*a,**kw):
    x=rd(self,*a,**kw)
    if self.name.endswith('.py'):x=x.replace('P=W.parents[2];D=P/',"P=Path(os.environ['K']);D=P/")
    return x
   P.read_text=resolved
   real=pandas.DataFrame.to_csv
   def redirected(self,path,*a,**kw):
    p=dest/P(path).name
    assert not p.exists()
    return real(self,p,*a,**kw)
   pandas.DataFrame.to_csv=redirected
   rp=pandas.DataFrame.to_pickle
   pandas.DataFrame.to_pickle=lambda self,path,*a,**kw:rp(self,dest/P(path).name,*a,**kw)
   script=P(nm+'.py'); code=script.read_text()
   print(part,H(script))
   exec(compile(code,str(script),'exec'),{'__name__':'__main__','__file__':str(script)})
   os._exit(0)
  except BaseException:traceback.print_exc();os._exit(1)
 rc=os.waitpid(pid,0)[1];print('finished',part,rc)
 for key in outs:
  f=dest/P(key).name;old=o/part/key
  if not f.exists()or rc:continue
  def data(f):
   with (gzip.open(f)if f.name.endswith('gz')else f.open('rb'))as z0:
    b=z0.read();l=b.splitlines();return b,len(l)-1,hashlib.sha256(b'\n'.join([l[0]]+sorted(l[1:]))).hexdigest()
  r=data(f);ref=data(old)
  xx.append([f.name,str(old.relative_to(o)),r[1],H(old),H(f),r[0]==ref[0],r[2]==ref[2],r[2],ref[2]])
tab(dest/'closure.tsv',xx)
print([q[:3]+q[5:7]for q in xx])
assert len(xx)==5 and all(q[6]for q in xx[1:])
