exec(open('native.py').read().split('prefix=sys.argv')[0])
from collections import defaultdict,Counter
import gzip,pickle
dest=w/('coverage'+os.environ['SLURM_JOB_ID']);dest.mkdir()
a=w/'run'; b=a/s;lock=pandas.read_pickle(a/'P23_R77_LOCK_R1_SERVER_ONLY.pkl')
U=set(lock['U']);by=lock['by']
def t(i):return lock['rr'][by[i]['analysis_round']]
I=set(pandas.read_pickle(b/'base.pkl')[1].reindex(sorted(U)).dropna().index)
st={i for p,i in pandas.read_pickle(b/'share.pkl')[1]}
assert st<=I<=U
out=[['time','no_sample','sample_no_profile','profile_not_stratified','stratified']]
for rr in ('R1','R2','R3'):
 ns=[sum(str(t(i)) in [rr,rr[1:]]for i in bag)for bag in [U,I,st]]
 out.append([rr,len({by[i]['admission_id']for i in U})-ns[0],ns[0]-ns[1],ns[1]-ns[2],ns[2]])
tab(dest/'status3.tsv',out)
print(out)
o0=list(csv.reader(open(o/h/'status3.tsv',encoding='utf-8-sig'),delimiter='\t'))
print('time',o0==[list(map(str,r))for r in out])
doc=o/'p23_questions_source_readback_20261209_R1/MAG_function_exact_catalog_key_readback.json'
d=json.loads(doc.read_bytes());ct=P(d['catalog_source']['path']);assert H(ct)==d['catalog_source']['sha256']
with ct.open(encoding='utf-8-sig')as f:
 R={q['original_MAG_id']:json.loads(q['original_quality_rows_JSON'])for q in csv.DictReader(f,delimiter='\t') if q['library_id'].replace('_','-')in U}
def quality(q):
 try:return float(q['Completeness'])>=50 and float(q['Contamination'])<10
 except:return False
agg=defaultdict(list)
for item in d['records']:
 g=R[item['MAG_id']]
 z='QCpass' if any(map(quality,g)) else 'below' if any(pandas.notna(row.get('Completeness'))and pandas.notna(row.get('Contamination'))for row in g)else 'unknown'
 ag=[]
 for lvl in ['g__','s__']:
  sets={a.split(lvl)[-1].split(';')[0].strip()for a in item['original_classifications'] if lvl in a}
  ag.append(len(sets)==1 and ''not in sets)
 agg[z].append((item['library'],*ag))
y=[['quality','count','libraries','resolved_genus','resolved_species']]
for z in ('QCpass','below','unknown'):
 xx=agg[z];y.append([z,len(xx),len({i[0]for i in xx}),sum(i[1]for i in xx),sum(i[2]for i in xx)])
tab(dest/'quality.tsv',y);print('quality',y,len(R),Counter(map(len,R.values())))
print('keys only',list(d['records'][0]),list(next(item[0]for item in R.values()if item))[:16])
q=list(csv.reader(gzip.open(o/s/'out_historic_audit01_12_quality.tsv.gz','rt',encoding='utf-8-sig'),delimiter='\t'))
print('S8b',q==[list(map(str,r))for r in y])
tab(dest/'sources.tsv',[['source','sha256']]+[[str(f),H(f)]for f in [doc,ct,o/h/'status3.tsv',o/s/'out_historic_audit01_12_quality.tsv.gz',b/'base.pkl',b/'share.pkl']])
with zipfile.ZipFile(o/'P23_F25_20261221_audit01.zip')as zr:
 old=list(csv.reader(io.StringIO(zr.read('12_quality.tsv').decode('utf-8-sig')),delimiter='\t'))
 assert old==q
 print('audit01 12 matches')
assert q==[list(map(str,r))for r in y] and o0==[list(map(str,r))for r in out]
