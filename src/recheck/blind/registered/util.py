import sys,os,time,csv,hashlib,json,math,traceback,subprocess,re,io
from collections import Counter,defaultdict
from pathlib import Path
dest=Path.cwd()
assert dest.name=='registered' and dest.parent.name=='blind' and os.getenv('SLURM_JOB_ID')
def nodata(ty,exc,tb):
    print('ERROR',ty.__name__,[(Path(f.filename).name,f.lineno,f.name) for f in traceback.extract_tb(tb)])
sys.excepthook=nodata
out=dest/os.environ['SLURM_JOB_ID']
base=dest.parents[2]
stage=base.parents[2]/'shared/06_Process/work/inputs_R12/PHASE_THREE_PROJECT_ANALYSIS_20261202_R1'
tables=base.parents[1]/'03_Results/Tables'
prod=base/'project_service_review_ready_20261205_R5/products'
manifest={'inputs':{},'job':out.name,'python':sys.version,'ncpus':os.environ['SLURM_CPUS_PER_TASK']}
def read(p,sha=None,key=None):
    if isinstance(p,dict):sha=p['sha256'];p=Path(p['path'])
    b=p.read_bytes(); h=hashlib.sha256(b).hexdigest()
    if sha:assert h==sha
    manifest['inputs'][key or p.name]=dict(bytes=len(b),sha256=h,pinned=bool(sha))
    return b
def doc(p,key=None):return json.loads(read(p,key=key))
def write(name,records):
    with (out/(name+'.tsv')).open('x',encoding='utf-8',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader();writer.writerows(records)
def seal():
    with (out/'provenance.json').open('x') as fp:json.dump(manifest,fp,indent=2)
def bh(values):
    ordered=sorted(((v,i) for i,v in enumerate(values) if v!=None),reverse=True)
    ans=[None]*len(values);acc=1.
    for rank,(v,i) in zip(range(len(ordered),0,-1),ordered):
        acc=min(acc,v*len(values)/rank);ans[i]=acc
    return ans
def num(s):return float(s) if s not in ('','NA','None','null',None) else None
cases={'SM':'P2301_SPECIES_MAIN_*_figure_source.tsv','SC':'P2301_SPECIES_COMPLETE_*_figure_source.tsv','SE':'P2301_SPECIES_ELAPSED_*_figure_source.tsv','FM':'P2301_70000002_MAIN_all_results*.tsv','FC':'P2301_70000002_COMPLETE_all_results*.tsv','FE':'P2301_70000002_ELAPSED_all_results*.tsv','TH':'P2302_LONGITUDINAL*all_registered_results.tsv'}
paths={k:next(tables.glob(v)) for k,v in cases.items()}
def original(k):
    return list(csv.DictReader(io.StringIO(read(paths[k]).decode('utf-8-sig')),delimiter='\t'))
def runtime():
    key=Path(__import__('os').environ['P23_DATA_HOME'])/'base/tools/four_project_preflight_20261114_r8/configuration/runtime/extension_runtime_R8.json'
    r=json.loads(read(key,'e2b2cc2d40746bb3753e58484e056e0aaee239e26080d95d8ca0493d2dfcf90b'))['R']
    read(r['binary'])
    env=dict(os.environ,**r['environment']);env['TMPDIR']=str(out)
    return [r['binary']['path'],'--vanilla','--slave'],env
def registry(k):
    if k=='SM': p=stage/'engineering_p23_approved_reml_registration_01/FORMAL_P2301_SPECIES_APPROVED_REML_FAMILY_R1/tables/hypothesis_registry.json'
    elif k in ('SC','SE'):
        d=stage/'products/P2301_CHECKPOINTED_ORIGINAL_FAMILIES_R2/attempt_0001/product/complete_families'
        p=d/('67fc90a170b209b4' if k=='SC' else '8925c9744694eb33')/'hypothesis_registry.json'
    elif k=='TH':p=prod/'FORMAL_P2302_LONGITUDINAL_MAIN_MERGE_R1/attempt_0002/product/tables/hypothesis_registry.json'
    else:
        p=prod/'FORMAL_P2301_FUNCTION_NEW_SOURCE_THREE_FAMILIES_FIT_R1/attempt_0004/product/hypothesis_registry.json'
        return [x for x in doc(p,'original_'+k) if x['scope']==dict(FM='main',FE='elapsed',FC='complete')[k]]
    return doc(p,'original_'+k)

