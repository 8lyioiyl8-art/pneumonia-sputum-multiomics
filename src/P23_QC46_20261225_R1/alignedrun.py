TARGET='aligned'
import os,sys,subprocess
from pathlib import Path
os.environ.update(LD_PRELOAD=str((Path('libs/libstdc++.so.6')).resolve()),NPY_DISABLE_CPU_FEATURES='AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL',OPENBLAS_CORETYPE='Haswell')
sys.exit(subprocess.call(['bash','../P23_QC3_20261224_R1/safe.sh', TARGET+'.py']))
