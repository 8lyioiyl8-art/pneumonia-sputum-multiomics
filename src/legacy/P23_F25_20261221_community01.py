from pathlib import Path
import os,sys,re,json,hashlib,zipfile,csv,io,math,pickle,datetime,itertools,collections,statistics as stat
from collections import defaultdict,Counter
P=Path.cwd();D=P/'06_Process/work';C=P/'05_Audit_Code/code';T=P/'03_Results/Tables';R=P.parent/'shared/06_Process/work/inputs_R12'
assert P.name=='P23' and os.environ.get('SLURM_JOB_ID')
os.umask(0o077)
sys.path.insert(0,str(C/'p23_figure_runtime_20261205_R1/dependencies'))
sys.path.append(str(Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/source/evn/envs/p1-clinical-statistics/lib/python3.11/site-packages'))
import numpy as np
def hashfile(f):
 with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
inputs={}
def pin(f,h=None):
 hx=hashfile(f);assert not h or h==hx,f.name
 inputs[f.name+'_'+hx[:8]]=hx;return f
pin(Path(__file__))
for key,h in [('LOCK_R1_SERVER_ONLY','c4f5dad778280addd075fc2247791ea3e4a278a51ac5e713d52d0d37e29c8eeb'),('N2_SERVER_ONLY_R1','f5f769ed0a49a3627fe55c27af3a646bee60af8d949554d86c59c3556a71c020')]:
 bag=pickle.loads(pin(D/('P23_R77_'+key+'.pkl'),h).read_bytes())
 globals().update(bag)
def adm(i):return by[i]['admission_id']
def pat(i):return by[i]['patient_id']
def rnd(i):return rr[by[i]['analysis_round']]
def day(i):return datetime.date.fromisoformat(str(by[i]['sample_time'])[:10])
def ns(s):
 s=list(s);return [len(s),len(set(map(adm,s))),len(set(map(pat,s)))]
def groups(s):
 g=defaultdict(dict)
 for i in sorted(s):
  assert rnd(i) not in g[adm(i)]
  g[adm(i)][rnd(i)]=i
 return g
def ends(s,l='R1',r='R3'):return {g[r]:g[l] for g in groups(s).values() if {l,r}<=g.keys()}
I=U.intersection(*(Y[p] for p in paths));e=ends(I);J=sorted(e)
Q={k:I.intersection(*(m for c,m in chem.items() if ct[c]==k)) for k in 'AB'}
def sub(i):return 'A' if i in Q['A'] else 'B'
assert ns(U)==[340,121,110] and ns(I)==[335,120,109] and ns(J)==[102,102,92] and Q['A']|Q['B']==I
def log(v):return math.log2(v+1e-6)
def tab(f):
 with pin(f).open(encoding='utf-8-sig') as fp:yield from csv.DictReader(fp,delimiter='\t')
FR=D/'p23_expansion_execution_20261210_R9/prepared_source_R1/frozen_model_rows_SERVER_ONLY.tsv'
pin(FR,'c5d3e1690e431f06ac0d0a940ef7fd7548b06eae97c69edceb8e8aefeeabae9e')
def js(f):return json.loads(pin(f).read_bytes())
def meta():return js(R/'PORTFOLIO_FORMAL_METADATA_20261203_R1/P23/metadata.json')
out={}
def clean(v):
 if v is None:return 'NA'
 if isinstance(v,(float,np.floating)):return format(v,'.12g') if np.isfinite(v) else 'NA'
 return str(v)
def row(n,h,*v):
 if n not in out:out[n]=[h.split()]
 assert len(v)==len(out[n][0]),(n,len(v),len(out[n][0]))
 out[n].append(v)
def pct(v):return np.percentile(v,[25,50,75]).tolist() if len(v) else [None]*3
def finish():
 dest=D/(Path(__file__).stem+'.zip')
 zrows={}
 with zipfile.ZipFile(dest,'x',compression=8) as z:
  for n,rows in out.items():
   buf=io.StringIO();csv.writer(buf,delimiter='\t',lineterminator='\n').writerows([list(map(clean,l)) for l in rows])
   z.writestr(n+'.tsv',buf.getvalue());zrows[n]=len(rows)-1
  z.writestr('manifest.json',json.dumps(dict(job=os.environ['SLURM_JOB_ID'],inputs=inputs,python=sys.version,numpy=np.__version__,rows=zrows),indent=2))
 print('PASS',hashfile(dest),zrows,flush=True)
old='GLYCOLYSIS PEPTIDOGLYCANSYN-PWY LPSSYN-PWY 1CMET2-PWY HEMESYN2-PWY ARGSYN-PWY'.split()
abx=list(ad)[3:];hist=list(ad)[:3]
def sid(k):return hashlib.sha256(('P23_original_MG_observation|'+str(k)).encode()).hexdigest()[:16]
def ztab(z,n):
 return list(csv.DictReader(io.StringIO(z.read(n+'.tsv').decode('utf-8-sig')),delimiter='\t'))
zz=zipfile.ZipFile(pin(T/'P23_R5_AF_70000004.zip'))
obs={sid(i):i for i in by}
sh={obs[r['code']]:float(r['Shannon_ln']) for r in ztab(zz,'B_Shannon')}
bc={(obs[r['left']],obs[r['right']]):float(r['distance'])for r in ztab(zz,'B_distances')}
def dist(i,j):return bc[i,j] if (i,j)in bc else bc[j,i]
tp={}
for ll in bb.values():
 for i in ll:tp.setdefault((adm(i),rnd(i)),{})[by[i]['sample_type']]=i
tp={v['痰液']:v['咽拭子'] for v in tp.values()if len(v)==2}
assert len(tp)==198 and all(day(i)==day(t) for i,t in tp.items()) and len(sh)==539
def earliest(s):
 return sorted(min(g,key=lambda i:(day(i),adm(i),i))for _,g in itertools.groupby(sorted(s,key=pat),pat))
def age(i):return float(cov[i]['age_years'])
def sex(i):return int(cov[i]['sex']=='male')
def elapsed(i):return float(cov[i]['elapsed_days'])
def batch(i):return int(cov[i]['recorded_batch']=='第一批次')
def getlab():
 cb=P.parent/'P4/02_RawData/_metadata/P4_clinical_english_20261114_R1.json'
 fp=cb.parent/Path(js(cb)['sheets']['Laboratory']['records_file']['path'].replace(chr(92),'/')).name
 aids=set(map(adm,U))
 with pin(fp).open(encoding='utf-8-sig') as f:
  for q in csv.DictReader(f):
   if q['admission_id'] in aids:yield q
def matrix(f,mp,ids=None):
 with pin(f).open(encoding='utf-8-sig') as fp:
  it=csv.reader(fp,delimiter='\t');h=next(it);ix={j:mp[k]for j,k in enumerate(h)if k in mp}
  for r in it:
   k=r[0]
   if ids is not None and k not in ids:continue
   if '|' in k:continue
   yield k,{i:float(r[j])for j,i in ix.items()if r[j] not in ('','NA','NaN','nan','None','NA_real_') and math.isfinite(float(r[j]))}
pathfile=R/'PHASE_THREE_PROJECT_ANALYSIS_20261202_R1/HUMANN_NATIVE_ZERO_REJOIN_20261203_R1/results/70000001/MG_PATHWAYS/matrix.tsv'
def sets(s):
 for k in ['all','A','B']:yield k,[j for j in s if k=='all' or sub(j)==k]
def state(p,j):return ''.join('+' if Y[p][i]>0 else '0' for i in (e[j],j))
def diff(p,i,j):return log(Y[p][j])-log(Y[p][i])
def samplegroups():
 for typ in ['痰液','咽拭子']:
  for v in sorted(rr.values()):
   yield ('sputum' if typ=='痰液' else 'throat'),v,sorted(i for i in (U if typ=='痰液' else tp.values()) if rnd(i)==v)
from scipy.stats import t as student
families=defaultdict(list);denoms={}
def reg(fam,label,mult,idx,M,y,j=1,cr=False,why='',support=None,loo=True):
 denoms[fam]=mult
 n=len(idx);ids=np.array(list(map(pat,idx)));ps,ii=np.unique(ids,return_inverse=True);G=len(ps)
 A=np.asarray(M,float);b=np.asarray(y,float);k=A.shape[1] if n else 0
 rank=np.linalg.matrix_rank(A) if n else 0
 rec=[label,*ns(idx),support,rank,k,why]+[None]*11
 families[fam].append(rec)
 if why:return
 if G<10 or G<=k or rank<k or np.ptp(b)==0 or support is not None and support<5:
  rec[7]='sparse' if G<10 or G<=k or (support is not None and support<5) else 'rank_or_constant';return
 W=np.linalg.pinv(A);fit=W@b;err=b-A@fit;beta=fit[j];df=G-1
 if cr:
  V=[];scores=[];pr=A@W
  for g in range(G):
   keep=np.where(ii==g)[0];L=np.eye(n)[keep]-pr[keep];T0=L[:,keep];u,v=np.linalg.eigh(T0)
   if u.min()<1e-9:rec[7]='leverage';return
   weight=(v@((v.T@W[j,keep])/np.sqrt(u)))
   scores.append(weight@err[keep]);V.append(weight@L)
  V=np.array(V);Z=V@V.T;df=np.trace(Z)**2/np.sum(Z*Z);se=np.linalg.norm(scores)
 else:
  scores=np.bincount(ii,weights=W[j]*err)
  se=np.linalg.norm(scores)*math.sqrt(G/(G-1)*(n-1)/(n-k))
 if se<1e-13 or not np.isfinite(se):rec[7]='no_variance';return
 h=student.ppf(.975,df)*se
 rec[7:15]=['OK',beta,se,df,beta-h,beta+h,2*student.sf(abs(beta/se),df),None]
 if loo:
  bb0=[]
  for g in range(G):
   a0=A[ii!=g];b0=b[ii!=g]
   if np.linalg.matrix_rank(a0)==k:bb0.append(np.linalg.lstsq(a0,b0,rcond=None)[0][j])
  if bb0:rec[15:]=[len(bb0),min(bb0),max(bb0),sum(x*beta<0 for x in bb0)]
def report():
 for fam,rr0 in families.items():
  mult=denoms[fam];valid=sorted([r for r in rr0 if r[7]=='OK'],key=lambda r:r[13]);adj=1.
  if mult:
   assert len(rr0)==mult,(fam,len(rr0),mult)
   for rank in range(len(valid),0,-1):
    r=valid[rank-1];adj=min(adj,r[13]*mult/rank);r[14]=adj
  for r in rr0:row('models','family planned comparison n stays patients support rank columns status beta se df lower upper p q loo_n loo_min loo_max sign_flips',fam,mult,*r)
  print(fam,len(rr0),len(valid),sum(r[14] is not None and r[14]<.05 for r in valid),flush=True)
def bootstrap(idx,delta,g):
 s=sorted(set(map(pat,idx)));ss=np.array([s.index(pat(i)) for i in idx])
 w=np.random.default_rng(20261221).multinomial(len(s),[1/len(s)]*len(s),size=2000)[:,ss]
 vals=[]
 for b in (1,0):
  sel=np.array(g)==b;v=w[:,sel];mass=v.sum(1)
  if not np.any(sel):return [None,None,None,0]
  vals.append(np.divide(v@np.asarray(delta)[sel],mass,out=np.full(len(mass),np.nan),where=mass>0))
 x=vals[0]-vals[1];x=x[np.isfinite(x)]
 return [np.mean(np.array(delta)[np.array(g)==1])-np.mean(np.array(delta)[np.array(g)==0]),*(np.percentile(x,[2.5,97.5]) if len(x)>=1900 else [None,None]),len(x)]

from scipy.spatial.distance import pdist,squareform
tree=pin(Path(__import__('os').environ['P23_DATA_HOME'])/'base/databases/project_db/kraken2/k2_standard_20260626/ktaxonomy.tsv')
taxa={}
with tree.open()as f:
 for s in f:
  k,q,r,dep,n=(x.strip()for x in s.split('|',4));taxa[k]=(q,r,n)
from functools import lru_cache
@lru_cache(None)
def levels(k):
 o={'P':'other','G':'other','S':k}
 for _ in range(100):
  if k in ('2','2157','10239','4751'):return tuple(o.values())
  if k not in taxa or k=='1':return None
  parent,r,n=taxa[k]
  if r in ('P','G'):o[r]=k
  k=parent
 return None
samples={}
for lib,(receipt,q) in js(D/'P23_R5_pins_70000003_SERVER_ONLY.json').items():
 i=lib.replace('_','-')
 if i not in by:continue
 dt=[Counter() for _ in range(3)]
 for r in tab(pin(Path(q['path']),q['sha256'])):
  l=levels(r['taxonomy_id'])
  if l:
   for g,k in enumerate(l):dt[g][k]+=int(r['new_est_reads'])
 tot=sum(dt[2].values());assert tot>0
 samples[i]=[{k:v/tot for k,v in a.items()} for a in dt]
 v0=np.array([v for v in samples[i][2].values()if v>0])
 assert abs(-v0@np.log(v0)-sh[i])<1.e-7
assert len(samples)==539
print('community validated',flush=True)
for g,rank in enumerate(['phylum','genus','species']):
 preset=set(cl+[tax[0]])if g==2 else set()
 top=set(preset)
 for site,v,s in samplegroups():
  tot=Counter();dom=Counter();det=Counter();meas=Counter()
  for i in s:
   kv=samples[i][g];tot.update(kv);dom.update([k for k,x in kv.items()if x==max(kv.values())]);det.update([k for k,x in kv.items()if x>0]);meas.update(kv.keys())
  top.update(k for k,x in tot.most_common(12))
  for k in sorted(tot):
   row('04_all','rank site round taxid name n reported positive dominant_including_ties mean_full_reference mean_reported',rank,site,v,k,taxa.get(k,('','','unresolved'))[-1],len(s),meas[k],det[k],dom[k],tot[k]/len(s),tot[k]/meas[k])
 for k in sorted(top):
  for site,v,s in samplegroups():
   for i in s:row('04_panel','rank taxid name site round code fraction_if_reported',rank,k,taxa.get(k,('','','unresolved'))[-1],site,v,sid(i),samples[i][g].get(k))
  for v in sorted(rr.values()):
   cnt=Counter()
   for i,j in tp.items():
    if rnd(i)==v:
     cnt[tuple('unreported' if k not in samples[l][g] else ('positive' if samples[l][g][k]>0 else 'zero')for l in [i,j])]+=1
   for l,n in cnt.items():row('04_paired','rank taxid round sputum throat n',rank,k,v,*l,n)
for v in sorted(rr.values()):
 idx=sorted(i for i in tp if rnd(i)==v)
 for tag,ix in [('paired',idx),('first',earliest(idx)),('complete',[i for i in idx if len(groups(tp)[adm(i)])==3])]:
  reg('03_'+tag, v,3 if tag=='paired' else 0,ix,[[1]]*len(ix),[sh[tp[i]]-sh[i]for i in ix],0,True)
 for i in idx:row('03_points','code stay patient round sputum throat gap',sid(i),sid(adm(i)),sid(pat(i)),v,sh[i],sh[tp[i]],sh[tp[i]]-sh[i])
 if v!='R1':
  ee=ends(tp,'R1',v);idx=sorted(ee)
  for tag,ix in [('paired',idx),('first',earliest(idx)),('complete',[i for i in idx if len(groups(tp)[adm(i)])==3])]:
   reg('03_delta_'+tag,v,2 if tag=='paired' else 0,ix,[[1]]*len(ix),[(sh[tp[i]]-sh[i])-(sh[tp[ee[i]]]-sh[ee[i]])for i in ix],0,True)
# independent earliest baseline; unadjusted location and dispersion checks
for h in hist:
 ix=earliest([i for i in U if i in ad[h] and rnd(i)=='R1'])
 cols=sorted(set().union(*(samples[i][2] for i in ix)));n=len(ix)
 M=np.array([[samples[i][2].get(k,0)for k in cols]for i in ix])
 A=squareform(pdist(M,'braycurtis'));L=np.eye(n)-1/n;K=-.5*L@(A**2)@L
 def per(g):
  v=g-g.mean();bt=v@K@v/(v@v);F=bt/(np.trace(K)-bt)*(n-2)
  Z=np.stack([g,1-g],axis=1);L0=np.eye(n)-(Z/Z.sum(0))@Z.T
  r=np.sqrt(np.maximum(0,((L0@K)*L0).sum(1)))
  bb0=(r@v)**2/(v@v)
  return [F,bt/np.trace(K),bb0/(((r-r.mean())**2).sum()-bb0)*(n-2)]
 g=np.array([ad[h][i]for i in ix]);rg=np.random.default_rng(20261221)
 val=per(g);perm=np.array([per(rg.permutation(g)) for _ in range(999)])
 row('20_baseline','history n positive pseudo_F R2 p_perm dispersion_F dispersion_p permutations',h,n,sum(g),*val[:2],(1+sum(perm[:,0]>=val[0]))/1000,val[2],(1+sum(perm[:,2]>=val[2]))/1000,999)
report()
finish()
