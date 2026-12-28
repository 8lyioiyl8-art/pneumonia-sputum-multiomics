from pathlib import Path as P
import io,os,sys,csv,json,gzip,hashlib,re,collections,pickle,warnings
warnings.simplefilter('ignore',DeprecationWarning)
import pandas as pd
from collections import Counter,defaultdict
wk=P.cwd().parent
sv=wk/'P23_SV_20261225_R1';s7=wk/'P23_S7_20261223_R1';s8=wk/'P23_S8_20261223_R1'
print('source audit job',os.getenv('SLURM_JOB_ID'))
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
root=wk.parents[2]/'shared/06_Process/work/inputs_R12/COMMON_FUNCTION'
print('path exists',root.is_dir())
def nums(st):
 return len(set(st)),len({adm(i)for i in st}),len({pat(i)for i in st}),[sum(time(i)==t for i in set(st)) for t in ('R1','R2','R3')]
print('total,admissions,patients,visits',nums(U),nums(I),nums({i for p,i in share}))
print('gap/n/adm/people/fc/tv/lead')
for label,g in list(pairs.groupby('gap'))+[('all',pairs),('adj',pairs[pairs.gap.astype(str).isin(['12','23'])])]:
 print(label,len(g),g.adm.nunique(),g.pat.nunique(),g.fc.count(),g.tv.count(),g.lead.count(), 'with TV unique patients',g.dropna(subset=['tv']).pat.nunique())
actual={(r.i,r.j)for r in pairs.itertuples()}
idx={(adm(i),time(i)):i for i in U}
expect={(idx[(c,t)],idx[(c,s)]) for c,t in idx for s in ('R2','R3') if s>t and (c,s)in idx}
print('all pairs align to master',expect==actual,'unique sample ids',len(set(pairs.i)|set(pairs.j)),'unique combos',len(actual))
print('library/visit profiles',Counter(Counter(map(adm,U)).values()))
fast={i for p,i in share}
for col in ('fc','tv','lead'):
 ss=set(pairs.loc[pairs[col].notna(),'i'])|set(pairs.loc[pairs[col].notna(),'j'])
 print(col,'specimens contributing',nums(ss),'outside stratification',len(ss-fast))
print('unusable for TV, profile present',sum(pairs.fc.notna()&pairs.tv.isna()),'both species records',sum(r.i in fast and r.j in fast and pd.isna(r.tv) for r in pairs.itertuples()))
print('TV subset',len(long),long.row.nunique(),long.f.nunique(), 'exact rows',set(long.row)==set(pairs.loc[pairs.tv.notna()].index))
print('one profile without species',[(len(F.columns),int((F.loc[i]>0).sum()),len([v for (p,j),v in di.items()if j==i]), sum(any('.s__' in k and v>0 for k,v in vals.items()) for (p,j),vals in di.items()if j==i)) for i in I-fast])
print('domain',len(F.columns),len(di),len(share),len(members),len(set(p for p,i in share)))
print('out D07 field check',pd.read_csv(s7/'out_D07.tsv.gz',sep='\t',nrows=1).columns.tolist())
print('end sample')
root=wk.parents[2]/'shared/06_Process/work/inputs_R12/COMMON_FUNCTION'
def nums(st):
 s0=set(st)
 return (len(s0),len({by[i]['admission_id']for i in s0}),len({by[i]['patient_id']for i in s0}),[sum(L['rr'][by[i]['analysis_round']]==t for i in s0) for t in ('R1','R2','R3')])
jpath=wk/'p23_questions_source_readback_20261209_R1/MAG_function_exact_catalog_key_readback.json'
d=json.loads(jpath.read_bytes());x=P(d['catalog_source']['path'])
print('MAG source',digest(jpath)[:16],x.is_file(),digest(x)==d['catalog_source']['sha256'])
def valid(q):
 try:return float(q['Completeness'])>=50 and float(q['Contamination'])<10
 except:return False
with x.open(encoding='utf-8-sig')as f:
 quality={q['original_MAG_id']:any(valid(z)for z in json.loads(q['original_quality_rows_JSON'])) for q in csv.DictReader(f,delimiter='\t') if q['library_id'].replace('_','-') in U}
print('catalog quality',len(quality),sum(quality.values()))
ids={i.replace('-','_'):i for i in U};mags=defaultdict(list);MAGS=set();good=set();allgood=set();spc=set();qualtot=totmag=0
for r in d['records']:
 i=ids[r['library']];MAGS.add(i)
 if quality[r['MAG_id']]:allgood.add(i)
 s={q.split('s__')[-1].strip()for q in r['original_classifications']if 's__'in q}
 if len(s)==1 and list(s)[0]:
  mags[i].append((list(s)[0],r['MAG_id']));totmag+=1
  if quality[r['MAG_id']]:
   good.add(i);spc.add(list(s)[0]);qualtot+=1
cand=set(mags); st={i for p,i in share}; matches=pd.read_pickle(s7/'matches.pkl')
mt=set();gc=set();mcs=0;ss=defaultdict(set);gg=defaultdict(set)
for f0,s0,ii,q0 in zip(*(matches[k].values.tolist() for k in ('function','species','i','passQC'))):
 mt.add(ii);ss[(f0,s0)].add(ii)
 if q0:
  gc.add(ii);mcs+=1;gg[(f0,s0)].add(ii)
print('MAG tallies',len(d['records']),totmag,qualtot,len(spc))
for k,v in [('MAGS',MAGS),('allgood',allgood),('mags unique',cand),('mags with quality',good),('I',I),('strat',st),('cand & I',cand&I),('cand & strat',cand&st),('strat outside cand',st-cand),('cand outside strat',cand-st),('matched',mt),('quality matched',gc)]:print(k,nums(v))
print('match rows',len(matches),mcs,mt<=st&cand,gc<=good)
native=Counter();mismatch=[];sel=set();units=set();arr=[]
def num(q):
 try:return int(float(q))
 except:return q
for r in csv.DictReader(gzip.open(s7/'out_D07.tsv.gz','rt',encoding='utf-8-sig'),delimiter='\t'):
 k=(r['function'],r['species'])
 ix=set(members[k]);g=gg.get(k,set());s=ss.get(k,set())
 if (len(ix),nums(ix)[2],len(s),len(g),nums(g)[2])!=tuple(num(r[c]) for c in ['native','patients','shared','sharedQC','peopleQC']):mismatch.append(k)
 if ix - cand:sel.add(k)
 if ix.isdisjoint(cand):units.add(k)
 native.update(ix)
 arr.append([*k,*[str(num(r[c]))for c in ['taxid','native','patients','shared','sharedQC','peopleQC']],format(float(r['q']),'.7g')if r['q'] not in ('','NA','nan')else ''])
print('D07 reviewed',len(arr),len(members),len(mismatch),set(native)==st,'outside',len(sel),'only',len(units),sum(native.values()))
print('D07 normalized',hashlib.sha256(json.dumps(sorted(arr)).encode()).hexdigest())
for l,cond in [('all',False),('adj',True)]:
 v=[(r.i,r.j)for r in pairs.itertuples() if (not cond or str(r.gap)!='13') and r.tv==r.tv]; us={i for v0 in v for i in v0}
 print(l,'usable',len(v),'ids',nums(us),'non-mag IDs',len(us-cand),'non-mag pairs',sum(i not in cand or j not in cand for i,j in v))
src={};raw_sha_ok=0;raw_total=0;wbos=0;seen=set();unclass=[]
for i in sorted(I):
 fj=root/('FUNCTION_'+i.replace('-','_'))/'execution_receipt.json'
 doc=json.loads(fj.read_bytes());o=next(o for o in doc['outputs'] if 'pathabundance'in o['role']and 'raw'in o['role'])
 x=P(o['path']);buf=x.read_bytes();raw_sha_ok+=int(hashlib.sha256(buf).hexdigest()==o['sha256']);raw_total+=1
 stash=defaultdict(dict);allrows=0;anyspecies=0
 for line in buf.decode().splitlines()[1:]:
  row=line.split('\t');key=row[0].split('|');pa=key[0].split(':')[0]
  if row[1]in ('','NA'):continue
  if '.s__' in key[-1]and float(row[1])>0:anyspecies+=1
  if pa not in F:continue
  allrows+=1
  stash[(pa,i)][key[-1] if len(key)>1 else 'total']=float(row[1])
 anycalls=False
 for k,v in stash.items():
  src[k]=v
  if v.get('total',0)>0 and any('.s__' in t and val>0 for t,val in v.items()):anycalls=True
 if anycalls:seen.add(i)
 else:unclass.append((L['rr'][by[i]['analysis_round']],len(stash),allrows,anyspecies,sum(any(key=='unclassified'and val>0 for key,val in u.items()) for u in stash.values())))
print('raw checks',raw_total,raw_sha_ok,'exact raw vs strata',len(src),src==di,'eligible',nums(seen),seen==st,'without mapped species (visit,paths,rows,positive species rows,unclassified paths)',unclass)
src_members=defaultdict(set);shkeys=set()
for (p0,i),v in src.items():
 if v.get('total',0)<=0:continue
 for k,a0 in v.items():
  if '.s__' in k and a0>0:
   sp=k.split('.s__')[-1].replace('_',' ');src_members[(p0,sp)].add(i);shkeys.add((p0,i))
print('original vs shares',len(shkeys),shkeys==set(share),len(src_members),{k:set(v)for k,v in members.items()}==dict(src_members))
print('END D03 raw checks')
sv=wk/'P23_SV_20261225_R1'/'res';s7=wk/'P23_S7_20261223_R1';s8=wk/'P23_S8_20261223_R1'
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def filekey(a):return hashlib.sha256(a).hexdigest()
print('SV hashes', [(k,digest(sv/(k+'.tsv'))[:14]) for k in ['E01_inputs','A05_summary','C01_models','C05_overlap']])
e={r['name']:r['sha256']for r in csv.DictReader((sv/'E01_inputs.tsv').open(encoding='utf-8-sig'),delimiter='\t')}
for b,lst in [(s7,'base strata share matches'),(s8,'private_pairs private_long')]:
 for name in lst.split():
  fname=name+'.pkl'
  print(fname,digest(b/fname)==e[fname])
t=gzip.open(s7/'out_D07.tsv.gz').read()
print('D07',len(t.splitlines()),filekey(t),filekey(b'\xef\xbb\xbf'+t),t[:115])
print('actual model files',[(i.name,i.stat().st_size) for i in s8.glob('out_*') if 'overall' in i.name.lower() or 'adjac' in i.name.lower()])

assert raw_total==raw_sha_ok==335 and src==di and seen==st and len(st)==334 and cand<st and len(cand)==317
assert shkeys==set(share) and not mismatch and {k:set(v)for k,v in members.items()}==dict(src_members)
assert (len(mt),len(gc),len(matches),mcs)==(303,198,609601,326771)
assert actual==expect and len(actual)==317
print('PASS source')
