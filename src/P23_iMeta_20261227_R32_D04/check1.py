from pathlib import Path as P
import io,os,sys,csv,json,gzip,hashlib,re,collections,pickle,warnings
warnings.simplefilter('ignore',DeprecationWarning)
import pandas as pd
from collections import Counter,defaultdict
wk=P.cwd().parent
sv=wk/'P23_SV_20261225_R1';s7=wk/'P23_S7_20261223_R1';s8=wk/'P23_S8_20261223_R1'
print('read-only check job',os.getenv('SLURM_JOB_ID'))
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def readfile(f):return f.read_text(encoding='utf-8-sig')
def load(f):return pickle.loads(f.read_bytes())
prior=readfile(P('../P23_iMeta_20261226_R32_D03/job-70000006.log'));freeze=json.loads(readfile(s8/'freeze.json'))
for f in [wk/'P23_R77_LOCK_R1_SERVER_ONLY.pkl',s7/'base.pkl',s7/'strata.pkl',s7/'share.pkl',s7/'out_D07.tsv.gz',s8/'private_pairs.pkl']:
 h=digest(f);assert h in prior
 print('verified',f.name,h[:14],'matches historical S8 freeze',h in freeze.values())
L=load(wk/'P23_R77_LOCK_R1_SERVER_ONLY.pkl')
by=L['by'];U=set(L['U'])
def adm(i):return by[i]['admission_id']
def time(i):return L['rr'][by[i]['analysis_round']]
def pat(i):return by[i]['patient_id']
X,Y,N,tp,ad,sh=load(s7/'base.pkl'); F=Y.reindex(sorted(U));I=set(F.dropna().index)
members,share=load(s7/'share.pkl')
di=load(s7/'strata.pkl')
pairs=load(s8/'private_pairs.pkl');long=load(s8/'private_long.pkl')

import numpy as np
import zipfile
csv.field_size_limit(50000000)
S=X.reindex(sorted(U)).fillna(0)
vals=S.to_numpy(dtype=float)
names=[str(k)for k in S.columns]; rr=[time(i)for i in S.index]
print('species matrix',vals.shape)
out={}
for j,r in enumerate(['R1','R2','R3']):
 ar=vals[[ix for ix,k in enumerate(rr)if k==r]]
 n=len(ar);m=ar.mean(0);p=(ar>0).sum(0);d=np.bincount(ar.argmax(1),minlength=len(names))
 for k,h in enumerate(names):
  out[h,r]=[n,int(p[k]),int(d[k]),m[k]]
key=lambda x:sum(out[x,r][-1]for r in ['R1','R2','R3'])/3
top=sorted(names,key=key,reverse=True)[:7]
print('full ranking',[(x,N.get(x),round(key(x)*100,6))for x in sorted(names,key=key,reverse=True)[:10]])
ori=s7/'out_historic_community01_04_all.tsv.gz';b04=s7/'out_B04.tsv.gz'
def lines(f):return csv.DictReader(gzip.open(f,'rt',encoding='utf-8-sig'),delimiter='\t')
orig={(v['taxid'],v['round']):v for v in lines(ori) if v['rank']=='species' and v['site']=='sputum' and v['taxid']in top}
a04={(v['id'],v['rnd']):v for v in lines(b04) if v['site']=='sputum'}
print('B04 cells mismatched',sum([int(v['n']),int(v['present']),int(v['dominant'])]!=out[k][:3]or abs(float(v['mean'])-out[k][-1])>1.e-9 for k,v in a04.items()))
def save(fn,cols,a):
 with open(fn,'w',encoding='utf-8-sig',newline='')as fo:
  w=csv.writer(fo,delimiter='\t',lineterminator='\n');w.writerow(cols);w.writerows(a)
raw=[]
for k in top:
 for r in ['R1','R2','R3']:
  v=orig[k,r];u=out[k,r]
  raw.append([k,v['name'],r,*u,int(v['positive']),v['dominant_including_ties'],v['mean_full_reference'],(k,r)in a04])
  if (k,r)not in a04:print('not in extract',k,r,u,v)
save('Fig1d_exact.tsv',['taxid','species','visit','specimens','positive','dominant','mean','prior_positive','prior_dom_with_ties','prior_mean','in_B04'],raw)
save('S10_detection.tsv',list(next(iter(orig.values()))),[list(v.values())for v in lines(ori)if v['rank']=='species' and v['site']=='sputum'and v['taxid']in top+['2921628']])
for j,tag in enumerate(['det','top','rel']):
 def val(k,r):
  v=out[k,r];return 100*v[j+1]/(v[0]if j<2 else 1)
 save('src_1d'+tag+'.tsv',['id','R1','R2','R3'],[[k]+[val(k,r)for r in ['R1','R2','R3']]for k in top])
b6=next(a/'out_B06_C05.tsv.gz' for a in (s7,wk/'P23_S7_pool_20261223_R1') if (a/'out_B06_C05.tsv.gz').is_file())
buckets=defaultdict(dict)
for v in lines(b6):buckets[v['source']][v['hypothesis_id']]=v
print('regression keys',[(k,len(v)) for k,v in buckets.items()])
source=wk.parents[1]/'03_Results/Tables'
print(source.is_dir())
src_cols=['feature_identity','hypothesis_id','result_status','patient_count','admission_count','sample_or_pair_count','model_row_count','effective_n','effective_n_definition','family_size','effect','ci_lower','ci_upper','p','q']
surf=[];recs=[]
for f in sorted(source.glob('P2301*figure_source*.tsv')):
 if not any(x in f.name for x in ['SPECIES','70000002','SPACE','REFERENCE','LONGITUDINAL']):continue
 region='';cnt=ok=miss=diff=0;ne=0;pop=Counter()
 print('scan',f.name,f.stat().st_size,flush=True)
 with f.open(encoding='utf-8-sig')as fo:
  for v in csv.DictReader(fo,delimiter='\t'):
   hid=v['hypothesis_id']
   if not region:
    opts=[k for k,b in buckets.items()if hid in b]
    if len(opts)!=1:print('keys',opts);break
    region=opts[0]
   if hid not in buckets[region]:miss+=1;continue
   g=buckets[region][hid];cnt+=1
   def equiv(x,y):
    if x==y or x in ('','NA','nan')and y in ('','NA','nan'):return True
    try:return abs(float(x)-float(y))<=1.e-9*max(abs(float(y)),1e-10)
    except:return False
   if not all(equiv(v.get(c,''),g.get(c,''))for c in ('feature_identity','result_status','effect','ci_lower','ci_upper','p','q','effective_n','family_size')):diff+=1
   if v['q']in ('','NA','nan'):continue
   ne+=1;pop[v['effective_n_definition']]+=1
   if float(v['q'])<.05:ok+=1
   if region.startswith('SPECIES') or region.startswith('70000002') or float(v['q'])<.05:
    surf.append([region]+[v.get(k,'')for k in src_cols])
 print(region,cnt,ne,ok,miss,diff,str(pop)[:140])
 recs.append([f.name,region,cnt,len(buckets.get(region,{})),ne,ok,miss,diff])
save('Coefficients.tsv',['source']+src_cols,surf)
save('Coefficients_check.tsv',['source_file','family','read','archived','with_q','q_below_005','absent','different'],recs)
for g in surf:
 if g[0]in ('SPECIES_MAIN','70000002_MAIN')and float(g[-1])<.05:print(g[0],g[1],g[2][-11:],g[4:8],g[-1])
print('DONE counts')
