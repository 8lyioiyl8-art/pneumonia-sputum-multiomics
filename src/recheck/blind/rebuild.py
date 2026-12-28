# Standalone read-only reconstruction from pinned quantity tables. No prior results as inputs.
import os, sys, traceback
from pathlib import Path
TARGET = Path.cwd()
assert TARGET.name=="blind" and TARGET.parent.name=="P23_iMeta_20261227_R32_D06" and os.environ.get("SLURM_JOB_ID")
OUT=TARGET/os.environ["SLURM_JOB_ID"]
def nodata(ty,exc,tb):
    print('ERROR',ty.__name__,[(Path(f.filename).name,f.lineno,f.name) for f in traceback.extract_tb(tb)])
sys.excepthook=nodata
import hashlib, hmac, csv, json, pickle
from collections import Counter, defaultdict
from functools import lru_cache
import pandas as pd
import numpy as np
import scipy
from scipy import stats
B=TARGET.parents[1]
M=B/'P23_S7_20261223_R1'
SHARED=B.parents[2]/'shared/06_Process/work/inputs_R12'
attest=dict(job=os.environ['SLURM_JOB_ID'],python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,files={},scope='independent reimplementation, historical numbers present in inherited handoff; no historical output or fitted statistics used')
def read(path,label=None,check=None):
    data=path.read_bytes()
    digest=hashlib.sha256(data).hexdigest()
    if check is not None: assert digest==check,'immutable input changed'
    if label: attest["files"][label]=digest
    return data
def freeze(file):
    f=M/file
    return pickle.loads(read(f,file,S8[str(f.relative_to(B))]))
def done():
    with (OUT/'manifest.json').open('x') as j:json.dump(attest,j,indent=2)
def save(rows,name):
    pd.DataFrame(rows).to_csv(OUT/(name+'.tsv'),sep='\t',mode='x',index=False,float_format='%.14g',na_rep='NA')
def hashbatch(ds): return dict(n=len(ds),sha256_sorted_newline=hashlib.sha256(('\n'.join(sorted(ds))+'\n').encode()).hexdigest())
S8=json.loads(read(B/'P23_S8_20261223_R1/freeze.json','S8_manifest_only'))
L=pickle.loads(read(B/'P23_R77_LOCK_R1_SERVER_ONLY.pkl','R77_membership_and_clinical','c4f5dad778280addd075fc2247791ea3e4a278a51ac5e713d52d0d37e29c8eeb'))
U=sorted(L['U'])
def meta(i):
    rec,info=L['by'][i],L['cov'][i]
    return dict(who=rec['patient_id'],stay=rec['admission_id'],time=rec['sample_time'][:10],visit=L['rr'][rec['analysis_round']],age=float(info['age_years']),male=int(info['sex']=='male'),day=float(info['elapsed_days']),b2=int(info['recorded_batch']!='第一批次'))
A=pd.DataFrame.from_records([meta(i) for i in U],index=U)
assert not A.duplicated(['stay','visit']).any() and A.groupby('stay').who.nunique().eq(1).all()
stays={s:dict(zip(part.visit,part.index)) for s,part in A.groupby('stay')}
tree=read(Path(__import__('os').environ['P23_DATA_HOME'])/'base/databases/project_db/kraken2/k2_standard_20260626/ktaxonomy.tsv','taxonomy')
parent={}; names={}
for line in tree.decode().splitlines():
    key,par,_,_,name=map(str.strip,line.split('|',4))
    parent[key]=par; names[key]=name
@lru_cache(None)
def keep(t):
    if t in {'2','2157','10239','4751'}:return True
    if t not in parent or t=='1' or parent[t]==t:return False
    return keep(parent[t])
pins=json.loads(read(B/'P23_R5_pins_70000003_SERVER_ONLY.json','species_quantitative_input_manifest'))
sources={k.replace('_','-'):v[1] for k,v in pins.items()}
spe={}; dig=[]; sh={}; top={}; ties=0
for i in U:
    spec=sources[i]; dig.append(spec['sha256'])
    raw=read(Path(spec['path']),check=dig[-1]).decode('utf-8-sig')
    c=Counter()
    for row in csv.DictReader(raw.splitlines(),delimiter='\t'):
        taxid=row['taxonomy_id']
        if keep(taxid): c[taxid]+=int(row['new_est_reads'])
    total=sum(c.values())
    spe[i]={k:v/total for k,v in c.items() if v}
    high=max(c.values()); winners=[k for k,v in c.items() if v==high]
    if len(winners)!=1:ties+=1
    top[i]=winners[0]
    sh[i]=stats.entropy(list(spe[i].values()))
attest['species_pinned_files']=hashbatch(dig)
attest['dominance_maximum_ties']=ties
A['shannon']=pd.Series(sh)
print('quantitative species and membership loaded',flush=True)
def dimensions(k,ids):
    q=A.loc[list(ids)]
    return dict(scope=k,n=len(q),people=q.who.nunique(),stays=q.stay.nunique())
def comp(u,v):
    ids=set(u).union(v)
    return sum(abs(u.get(k,0)-v.get(k,0)) for k in ids)/(sum(u.values())+sum(v.values()))

