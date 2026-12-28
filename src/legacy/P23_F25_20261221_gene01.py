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
import bz2
sp=['Pseudomonas aeruginosa','Klebsiella pneumoniae','Streptococcus pneumoniae','Haemophilus influenzae','Stenotrophomonas maltophilia','Proteus mirabilis','Escherichia coli','Staphylococcus haemolyticus']
def ck(x,h=None):pin(x,h)
locked=st
d=js(D/'p23_questions_source_readback_20261209_R1/MAG_function_exact_catalog_key_readback.json')
x=Path(d['catalog_source']['path']);ck(x,d['catalog_source']['sha256'])
def valid(q):
 try:return float(q['Completeness'])>=50 and float(q['Contamination'])<10
 except:return False
quality={q['original_MAG_id']:any(valid(z) for z in json.loads(q['original_quality_rows_JSON']))for q in tab(x) if q['library_id'].replace('_','-') in U}
print('quality',len(quality),sum(quality.values()),flush=True)
assert len(d['records'])==6408 and len(quality)==6408
mp=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/restored/f08dd9b2/lib/python3.10/site-packages/humann/data/pathways'
f=mp/'metacyc_pathways_structured_filtered_v24_subreactions';ck(f)
rmap=defaultdict(set);defs={}
for ln in f.read_text().splitlines():
 z=ln.split('\t');p=z[0]
 if p not in paths+old:continue
 defs[p]=z[1]
 for tok in re.findall(r'[A-Za-z0-9_.+-]+',z[1]):
  if tok!='+':rmap[tok.lstrip('-')].add(p)
assert len(defs)==13
f=mp/'metacyc_reactions_level4ec_only.uniref.bz2';ck(f)
mapping=defaultdict(set);rx=defaultdict(set);ec={}
with bz2.open(f,'rt')as g:
 for ln in g:
  z=ln.strip().split('\t')
  if z[0] not in rmap:continue
  ec[z[0]]=z[1]
  for u in z[2:]:
   if u.startswith('UniRef90_'):mapping[u]|=rmap[z[0]];rx[u].add(z[0])
print('map',len(mapping),flush=True)
mags=defaultdict(list)
for r in d['records']:
 s={q.split('s__')[-1].strip() for q in r['original_classifications'] if 's__' in q}
 if len(s)==1 and list(s)[0]:mags[r['library']].append((list(s)[0],r['MAG_id'],r['hits']))
st=defaultdict(set);contrib={};reach=defaultdict(set);qn=defaultdict(set);sums=[]
def name(q):return q.split('.s__')[-1].replace('_',' ') if '.s__' in q else 'unclassified'
for idx,i in enumerate(sorted(U)):
 lib=i.replace('-','_');root=R/('COMMON_FUNCTION/FUNCTION_'+lib)
 rec=js(root/'execution_receipt.json')
 ed={v['role']:v for v in rec['outputs']}
 def tb(k):
  q=ed[lib+'.'+k+'.long.tsv'];x=Path(q['path']);ck(x,q['sha256']);return tab(x)
 named=set();v=defaultdict(Counter);genes=defaultdict(set)
 for q in tb('pathabundance'):
  a,_,s=q['feature_id'].partition('|');p=a.split(':')[0]
  if s and p in paths+old and float(q['value'])>0 and name(s)!='unclassified':named.add((p,name(s)));st[p,name(s),'native'].add(i)
 for q in tb('genefamilies'):
  u,_,s=q['feature_id'].partition('|')
  if not s or u not in mapping:continue
  val=float(q['value'])
  if not val>0:continue
  sn=name(s);genes[sn].add(u)
  for p in mapping[u]:
   v[p][sn]+=val
   for r in rx[u]:
    if p in rmap[r]:reach[p,r,'any' if sn=='unclassified' else 'named'].add(i)
    if p in rmap[r] and sn in (sp[1],sp[6]):reach[p,r,sn].add(i)
 for p in paths:
  z=v[p];un=z.pop('unclassified',0.);total=sum(z.values())
  if total:
   share={s:q/total for s,q in z.items()};contrib[p,i]=(1/sum(t*t for t in share.values()),un/(total+un),share)
 for sn,mag,h in mags[lib]:
  if sn not in genes and sn not in sp:continue
  x=Path(h['path']);ck(x,h['sha256'])
  hits=set()
  with x.open() as fh:
   for ln in fh:
    ar=ln.split('\t')
    if len(ar)>=2 and ar[1].split('|')[0] in mapping:hits.add(ar[1].split('|')[0])
  for u in sorted(hits&genes[sn]):
   for path in sorted(mapping[u]):
    if (path,sn) in named:
     row('16_joint_genes','code member path MAG quality family reactions',sid(i),sn,path,sid(mag),int(quality[mag]),u,';'.join(sorted(t for t in rx[u]if path in rmap[t])))
  for p in set().union(*(mapping[u] for u in hits)):
   for lab in ['all']+(['quality'] if quality[mag] else []):st[p,sn,'MAG_'+lab].add(i)
  for p in set().union(*(mapping[u] for u in hits & genes[sn])):
   for lab in ['all']+(['quality'] if quality[mag] else []):
    st[p,sn,'shared_'+lab].add(i)
    if (p,sn) in named:st[p,sn,'joint_'+lab].add(i)

 if idx%50==0:print('verified',idx,flush=True)
for k in set(locked)|set(st):
 assert locked.get(k,set())==st.get(k,set()),k
print('exact joined sets validated')
finish()
