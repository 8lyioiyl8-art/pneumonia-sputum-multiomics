#!/bin/bash
set -eu
umask 077
E=${P23_DATA_HOME:?}/base/environments/source/evn/envs
export PYTHONFAULTHANDLER=1
export LD_LIBRARY_PATH=$PWD/libs:${P23_DATA_HOME:?}/base/environments/revision_env_py311/lib:$E/p1-clinical-statistics/lib:$E/p1-control/lib:$E/p1-plotting/lib:${LD_LIBRARY_PATH:-}
export OPENPYXL_LXML=False
export PYTHONPATH=$PWD/extra:$PWD/lib:$E/p1-clinical-statistics/lib/python3.11/site-packages:$E/p1-control/lib/python3.11/site-packages:$E/p1-plotting/lib/python3.11/site-packages
export MPLCONFIGDIR=$PWD/mpl
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
${P23_DATA_HOME:?}/base/environments/revision_env_py311/bin/python -BuS -c 'import hashlib,hmac,lxml.etree,runpy,sys;runpy.run_path(sys.argv[1],run_name="__main__")' "$@"
