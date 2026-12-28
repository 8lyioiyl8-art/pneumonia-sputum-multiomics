exec(open("base.py").read())
import traceback,time,warnings
warnings.filterwarnings('ignore')
print('ready for import',datetime.datetime.now())
env=P(__import__('os').environ['P23_DATA_HOME'])/'base/environments/source/evn/envs'
sys.path.extend([str(env/a/'lib/python3.11/site-packages')for a in ['p1-clinical-statistics','p1-control','p1-plotting']]+[str(o/'P23_R12_20261225'/a)for a in ['lib','extra']])
sys.modules['numexpr']=sys.modules['bottleneck']=None
import hashlib,hmac,numpy,pandas,scipy,scipy.stats
print('ready',datetime.datetime.now(),numpy.__version__,pandas.__version__,numpy.__file__,scipy.__version__)
root=w/'run'
def safe(key,arg):
 if key=='open':
  fn,md,fl=arg
  if not isinstance(fn,int) and fl&(os.O_WRONLY|os.O_RDWR|os.O_CREAT|os.O_TRUNC|os.O_APPEND):
   p=P(fn).resolve()
   if w not in p.parents and not str(p).startswith(('/dev/null','/tmp/')):raise PermissionError(str(p))
def go(key):
 assert re.fullmatch(r'[a-zA-Z0-9_]+/[a-zA-Z0-9_]+',key)
 loc,name=key.split('/');base={'s':s,'v':v,'j':j,'e':e,'r':'','w':None}.get(loc,loc)
 folder=root/base if base!=None else w
 src=folder/(name+'.py')
 print('RUN',key,datetime.datetime.now())
 pid=os.fork()
 if pid==0:
  try:
   os.chdir(folder)
   sys.addaudithook(safe)
   real=P.read_text
   def redirect(self,*args,**kw):
    x=real(self,*args,**kw)
    if self.name.endswith('.py'):x=x.replace('P=W.parents[2];D=P/',"P=Path(os.environ['K']);D=P/")
    return x
   P.read_text=redirect
   code=src.read_text()
   print('script',key,H(src))
   sys.path.insert(0,str(folder))
   exec(compile(code,str(src),'exec'),{'__name__':'__main__','__file__':str(src)})
   print('PASS',key,datetime.datetime.now());os._exit(0)
  except BaseException:traceback.print_exc();os._exit(1)
 status=os.waitpid(pid,0)[1]
 print('END',key,status)
 return status
prefix=sys.argv[1]
for y in range(2600):
 for f in sorted(w.glob(prefix+'*.queue')):
  commands=f.read_text().strip().split()
  f.rename(f.with_suffix('.started'))
  failed=[]
  for key in commands:
   if go(key):failed.append(key)
  f.with_suffix('.finished').write_text('failed='+' '.join(failed))
 if (w/(prefix+'.stop')).exists():break
 time.sleep(1)
