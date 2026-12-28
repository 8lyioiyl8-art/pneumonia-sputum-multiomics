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
md=meta();h0=[r for r in md['admissions'] if r['fixed_group']=='HDZ对照']
row('01_HDZ','n ages q25 median q75 male female',len(h0),sum(bool(q['age_years']) for q in h0),*pct([float(q['age_years'])for q in h0 if q['age_years']]),sum(q['sex']=='男' for q in h0),sum(q['sex']=='女' for q in h0))
starts={q['admission_id']:str(q['admission_time'])[:10] for q in md['admissions']}
fs={a:min(g.values(),key=day)for a,g in groups(U).items()}
print('date',Counter((len(v),v[4:5])for a,v in starts.items() if a in fs),flush=True)
labs={'White blood cell count':('WBC','*10^9/L'),'Albumin (bromocresol green method)':('ALB','g/L'),'High-sensitivity C-reactive protein':('hsCRP','mg/L')}
blood=defaultdict(lambda:defaultdict(list));micro=defaultdict(lambda:defaultdict(set))
raw=defaultdict(Counter)
for x in getlab():
 a=x['admission_id'];dt=x['specimen_collection_time'];key=x['laboratory_test_name'];unit=x['laboratory_unit'];v=x['laboratory_result_verbatim'].strip();ty=x['specimen_type'];panel=x['laboratory_panel_verbatim_zh']
 if not re.match(r'^\d{4}-\d\d-\d\d',dt):continue
 if key in labs and ty=='venous blood' and unit==labs[key][1] and dt[:10]==starts[a]:
  try:
   y=float(v)
   if math.isfinite(y):blood[labs[key][0]][a].append((dt,y))
  except:pass
 if ty not in ['sputum','nasopharyngeal swab','bronchial lavage fluid','bronchoalveolar lavage fluid','throat swab']:continue
 tests=[]
 if panel in ['呼吸道病原体核酸检测六项','（痰）下呼吸道病原菌核酸六项'] and v in ('阴性','阳性'):
  tests=[('PCR6',key if v=='阳性'else '')]
 elif 'Routine culture and identification' in key:
  species=key.split(' | ')[0]if ' | 'in key else ''
  if species and re.search('susceptib|antibiotic|resist|beta.lact|[0-9]',species,re.I):species=''
  tests=[('culture_named',species)]
 elif 'Fungal culture and identification'in key:tests=[('fungal_named',key.split(' | ')[0]if ' | ' in key else '')]
 for t0,tgt in tests:
  for label,yes in [('stay',True),('admission',dt[:10]==starts[a]),('first_sputum',dt[:10]==str(day(fs[a])))]:
   if yes:micro[label,t0,ty][a].add(tgt)
for label,sg in [('all',set(fs)),('first',{adm(i)for i in earliest(fs.values())})]:
 for k,aa in blood.items():
  vals=[sorted(aa[a])[0][1]for a in sg if a in aa]
  row('01_labs','scope label total n multi missing q25 median q75',label,k,len(sg),len(vals),sum(len(aa[a])>1 for a in sg if a in aa),len(sg)-len(vals),*pct(vals))
 for (window,tst,ty),aa in micro.items():
  measured=sg&aa.keys()
  for name in ['ANY_NAMED']+sorted(set().union(*(aa[a]for a in measured))-{''}):
   pos=[a for a in measured if (len(aa[a]-{''})if name=='ANY_NAMED'else name in aa[a])]
   row('01_micro','scope window method specimen organism eligible measured detected people_detected',label,window,tst,ty,name,len(sg),len(measured),len(pos),ns([fs[a]for a in pos])[2])
print('blood',out.get('01_labs'))
print('names',sorted({x for v0 in micro.values()for s in v0.values() for x in s})[:50])
finish()
