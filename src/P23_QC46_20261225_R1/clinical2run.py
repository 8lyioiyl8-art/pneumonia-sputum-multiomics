TARGET='clinical2'
import os,sys,subprocess
from pathlib import Path
os.environ.update(LD_PRELOAD=str((Path('libs/libstdc++.so.6')).resolve()),MALLOC_ARENA_MAX='2',PYTHONMALLOC='malloc')
sys.exit(subprocess.call(['bash','../P23_QC3_20261224_R1/safe.sh', TARGET+'.py']))
