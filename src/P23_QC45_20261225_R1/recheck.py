import subprocess,os
from pathlib import Path
assert os.getenv("SLURM_JOB_ID")
env0="""import sys,os
from pathlib import Path
E=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/source/evn/envs'
sys.path.extend([str(E/k/'lib/python3.11/site-packages')for k in ['p1-clinical-statistics','p1-control','p1-plotting']]+[str(Path.cwd()/k) for k in ['lib','extra']])
sys.modules['numexpr']=sys.modules['bottleneck']=None
import hashlib,hmac,numpy,pandas,scipy.stats,runpy
print('ENV',pandas.__version__,numpy.__version__)
runpy.run_path(sys.argv[1],run_name='__main__')
"""
env=dict(os.environ)
for k in ['PYTHONPATH','LD_LIBRARY_PATH','LD_PRELOAD']:env.pop(k,None)
env['OPENBLAS_NUM_THREADS']='1'
for n in ['pk','dt']:
 subprocess.run([str(Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/revision_env_py311/bin/python'),'-Bu','-c',env0,n+'.py'],env=env,check=True)
