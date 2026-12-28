from pathlib import Path
import os,sys,hashlib,zipfile,pickle,io,collections,json
assert os.environ.get('SLURM_JOB_ID')
os.umask(0o077)
W=Path.cwd();P=W.parents[2];D=P/'06_Process/work';R=P.parent/'shared/06_Process/work/inputs_R12/COMMON_MATRIX_BUNDLES'
M=Path(__import__('os').environ['P23_DATA_HOME'])/'inputs/assays/metabolomics/sputum/ASSAY91004/Report'
MD=M/'results_origin/1_Quality_Control/1.3_DataPreprocess'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def lock():
 f=D/'P23_R77_LOCK_R1_SERVER_ONLY.pkl'
 assert sha(f)=='c4f5dad778280addd075fc2247791ea3e4a278a51ac5e713d52d0d37e29c8eeb'
 return pickle.loads(f.read_bytes())

import re
ev=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/source/evn/envs'
for k in ['p1-clinical-statistics','p1-control']:
 sys.path.append(str(ev/k/'lib/python3.11/site-packages'))
import numpy as np,pandas as pd
def cols(code,mode):
 return pd.DataFrame(json.loads((R/f'MATRIX_BUNDLE_ASSAY{code}_CURRENT/product/{mode}_columns.json').read_bytes()))
q=zipfile.ZipFile('QP.zip')
def table(f):return pd.read_csv(f,sep='\t',low_memory=False)
def save(t,n):t.to_csv(n+'.tsv',sep='\t',index=False)
def report(n,t):print(n,t,flush=True)

L=lock()
by=L['by'];U=sorted(L['U'])
meta=json.loads((R.parent/'PORTFOLIO_FORMAL_METADATA_20261203_R1/P23/metadata.json').read_bytes())
A=pd.DataFrame([dict(i=i,s=by[i]['sample_id'],pat=by[i]['patient_id'],adm=by[i]['admission_id'],day=by[i]['sample_time'][:10],rnd=L['rr'][by[i]['analysis_round']]) for i in U]).set_index('i')
print('meta',list(meta.keys()),list(L['cov'][U[0]]))

aa=pd.DataFrame(L['cov']).T.loc[U]
A['age']=aa.age_years.astype(float);A['sex']=(aa.sex=='male').astype(float);A['day0']=aa.elapsed_days.astype(float);A['off']=A.day0-A.groupby('rnd').day0.transform('median')
A['src']=aa.recorded_batch
C=P/'05_Audit_Code/code';T=P/'03_Results/Tables'
def old(n):return (C/('P23_F25_20261221_'+n+'.py')).read_text(encoding='utf-8-sig')
def zread(n):return zipfile.ZipFile(D/('P23_F25_20261221_'+n+'.zip'))
def csv7(n):return pd.read_csv(P/('02_RawData/_metadata/P23_'+n+'_20261114_R1.csv'),dtype=str,keep_default_na=False)
def spans(a):
 for h,l in ('12','23','13'):
  u=a.reset_index().pivot(index='adm',columns='rnd',values='i').reindex(columns=['R'+h,'R'+l]).dropna()
  yield h+l,*u.values.T
def gz(df,n):df.to_csv('out_'+n+'.tsv.gz',sep='\t',index=False,float_format='%.10g',compression={'method':'gzip','compresslevel':2})

from scipy.stats import t as student,binomtest
from scipy.spatial.distance import braycurtis
def bh(p,m=None):
 p=np.asarray(p);i=np.where(np.isfinite(p))[0];i=i[np.argsort(p[i])]
 q=np.full(len(p),np.nan);q[i]=np.minimum(1,np.minimum.accumulate((p[i]*(m or len(p))/np.arange(1,len(i)+1))[::-1])[::-1]);return q
def ci(x,g,boot=True):
 x=np.atleast_1d(x);g=np.asarray(g);z=np.isfinite(x);x=x[z];g=g[z];u,c=np.unique(g,return_inverse=True);G=len(u);n=len(x)
 if G<2:return [n,G,np.mean(x)if n else np.nan]+[np.nan]*7
 b=x.mean();nn=np.bincount(c);s=np.bincount(c,weights=x);se=np.linalg.norm((s-nn*b)/np.sqrt(1-nn/n))/n
 a=nn/(n-nn);df=n*n/(np.sum(nn**2)+ (a@a)**2-np.sum(a**4)) if False else (n**2)/(np.sum(nn**2)+np.sum(nn*a)**2-np.sum((nn*a)**2))
 d=student.ppf(.975,df)*se
 l,h=np.nan,np.nan
 if boot:
  w=np.random.default_rng(20261223).multinomial(G,[1/G]*G,2000);l,h=np.quantile((w@s)/(w@nn),[.025,.975])
 return [n,G,b,se,df,b-d,b+d,2*student.sf(abs(b/se),df)if se>1e-14 else np.nan,l,h]
cc='n patients beta se df lower upper p boot025 boot975'.split()
def log(x):return np.log2(x+1e-6)

X,Y,N,tp,ad,sh=pickle.load(open('base.pkl','rb'))
S=X.reindex(U);F=Y.reindex(U);I=F.dropna().index
SH=pd.DataFrame({'Shannon':pd.Series(sh)}).reindex(U)
def first(a):return a.sort_values(['day','adm']).drop_duplicates('pat')
def delta(t,i,j):return t.reindex(j)-t.reindex(i).set_axis(j)
def site(t):
 ids=sorted(tp)
 return t.reindex([tp[i]for i in ids]).set_axis(ids)


import gzip
from collections import defaultdict,Counter
def write(rows,cols,n):
 o=pd.DataFrame(rows,columns=cols.split())
 o.to_csv('fx_E01_'+n+'.tsv',sep='\t',index=False)
 return o
files={'reac_xref':'26fe01a96bfbe18f05f5a8c76338544f','chem_xref':'80485ae7779f7e28243afa5e0455191c','chem_prop':'bc2570e0f73d7d0b5d85bf9e012d208f'}
def lines(name):
 d=hashlib.md5()
 with gzip.open('fx_mnx_'+name+'.tsv.gz','rb')as f:
  for s in f:
   d.update(s)
   if not s.startswith(b'#'):yield s.decode('utf8').rstrip('\n').split('\t')
 assert d.hexdigest()==files[name]
 print(name,'OK')
mp=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/restored/f08dd9b2/lib/python3.10/site-packages/humann/data/pathways'
fmap=mp/'metacyc_pathways_structured_filtered_v24_subreactions'
paths=defaultdict(set);rx=defaultdict(set);refs=[]
for line in fmap.read_text().splitlines():
 p,eq=line.split('\t')[:2]
 if p not in F:continue
 for tok in eq.split():
  if tok in ('(',')',',','+','-'):continue
  r=tok.lstrip('-');paths[p].add(r);rx[r].add(p);refs.append([p,r,int(tok.startswith('-'))])
print('paths',len(paths),len(rx),'missing',sorted(set(F)-set(paths))[:10])
write(refs,'pathway reaction optional','membership')
info={};parts=defaultdict(list);molecules=set()
for row in lines('reac_xref'):
 if not row[0].startswith('metacyc.reaction:'):continue
 r=row[0].split(':',1)[1]
 if r not in rx:continue
 eq=row[2].split('||')[-1];sp=re.split(r'\s+(<=>|-->|<--|=>|=)\s+',eq)
 info[r]=(row[1],eq,sp[1] if len(sp)==3 else '?')
 if len(sp)!=3:continue
 for side,half in enumerate((sp[0],sp[2])):
  for cm in re.findall(r'metacycM:([^\s@]+)',half):
   molecules.add(cm);parts[r].append((cm,'left' if not side else 'right'))
print('mapped',len(info),len(parts),len(molecules),Counter(t[-1]for t in info.values()))
print('unparsed',[(r,t[1][:160])for r,t in info.items()if r not in parts][:2])
cols=['ID','mode','Name','Reference Ion','Formula','InChI Key','KEGG ID','HMDB ID','m/z','RT [min]','Total score','aligned']
a,b=[pd.read_csv('out_M08_'+str(k)+'.tsv',sep='\t',usecols=cols,keep_default_na=False,dtype=str).sort_values('ID').reset_index(drop=True)for k in [1,2]]
assert a.equals(b) and a.ID.is_unique
print('input',len(a),a['KEGG ID'].ne('').sum(),a['InChI Key'].ne('').sum())
valid=lambda v:bool(re.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]',v))
ink=set(x for x in a['InChI Key'] if valid(x))
keg=set(a['KEGG ID'])
maps=defaultdict(set);kmap=defaultdict(set)
for row in lines('chem_xref'):
 if row[1]in ('EMPTY','BIOMASS',''):continue
 if row[0].startswith('metacyc.compound:'):
  c=row[0].split(':',1)[-1]
  if c in molecules:maps[c].add(row[1])
 if row[0].startswith('kegg.compound:'):
  c=row[0].split(':',1)[-1]
  if c in keg:kmap[c].add(row[1])
need=set.union(set(),*maps.values(),*kmap.values())
keys=defaultdict(set);prop={}
for row in lines('chem_prop'):
 if len(row)<8:continue
 mid,nm,src,form,charge,mass,inchi,key=row[:8]
 if mid in need or key in ink:
  prop[mid]=(nm,key,form,src)
  if key in ink:keys[key].add(mid)
rows=[];rev=defaultdict(set);direct=defaultdict(list)
for r,ms in parts.items():
 for c,side in ms:
  for mid in sorted(maps[c] or {''}):
   nm,key,form,src=prop.get(mid,('','','',''))
   rows.append([r,c,side,info[r][-1],mid,nm,key,form,src,len(maps[c])])
   if mid:rev[mid].add((r,c,side))
write(rows,'reaction metacyc_compound side arrow mnx name key formula source choices','participants')
rout=write([[r,len(rx[r]),*info.get(r,('','','')),len(parts[r]),sum(bool(maps[c])for c,s in parts[r])]for r in sorted(rx)],'reaction pathways mnxr equation arrow participants resolved','reactions')
def cat(k,key):
 a1=keys[key];a2=kmap[k]
 if a1 and a2 and not a1&a2:return 'conflict',a1|a2
 if len(a1)>1:return 'ambiguous',a1
 if a1:return 'exact_key',a1
 if len(a2)==1:return ('id_check_form'if valid(key)else 'id_only'),a2
 if a2:return 'ambiguous',a2
 return ('unresolved'if valid(key) or k else 'no_id'),set()
meta=[];bridge=[];provenance=[];old=table('out_historic_chem01_17_roles.tsv.gz').fillna('')
for _,z in a.iterrows():
 pk=z['ID'];k=z['KEGG ID'];key=z['InChI Key'];status,mids=cat(k,key)
 found=set();strict=set();pw=set();strictpw=set()
 for mid in sorted(mids):
  for r,c,side in sorted(rev[mid]):
   arrow=info[r][2]
   role=('product'if (side=='left')==(arrow=='<--')else 'substrate')if arrow in ('-->','<--','=>')else 'participant'
   ok=status=='exact_key' and len(maps[c])==1 and z['aligned']=='True' and valid(key) and prop[mid][1]==key
   for p in sorted(rx[r]):
    found.add(r);pw.add(p)
    if ok:strict.add(r);strictpw.add(p)
    bridge.append([pk,z.Name,key,k,mid,c,p,r,side,arrow,role,status,ok])
 meta.append([status,','.join(sorted(mids)),len(found),len(pw),len(strict),len(strictpw)])
a[['match','mids','candidate_rxn','candidate_paths','strict_rxn','strict_paths']]=meta
a.to_csv('fx_E01_peaks.tsv',sep='\t',index=False)
o=write(bridge,'ID name key kegg mid compound pathway reaction side arrow role status same_key','links')
s=o[o.same_key==True]
for t in old.itertuples():
 ids=set(a[a['KEGG ID']==t.KEGG].ID)if t.KEGG else set()
 hits=o[(o.ID.isin(ids))&(o.reaction==t.reaction)&(o.pathway==t.pathway)]
 provenance.append([t.signal,t.KEGG,t.reaction,t.pathway,','.join(sorted(ids)),len(hits),hits.same_key.sum()])
write(provenance,'historic_label KEGG reaction pathway current_peaks candidate exact','historic')
count=write([[p,len(paths[p]),sum(r in info for r in paths[p]),sum(bool(parts[r]) for r in paths[p]),o[o.pathway==p].ID.nunique(),s[s.pathway==p].ID.nunique()] for p in F],'pathway reaction_n with_equation with_participant candidates exact','pathways')
print('counts',a.groupby('match').agg(n=('ID','size'),linked=('candidate_rxn',lambda t:(t>0).sum()),exact=('strict_rxn',lambda t:(t>0).sum())))
print('strict',s.nunique().to_dict(),len(s),s.role.value_counts().to_dict())
print('paths',len(count),count.with_equation.gt(0).sum(),count.with_equation.eq(count.reaction_n).sum(),len(rout),rout.participants.gt(0).sum())
print(s.groupby('name').reaction.nunique().nlargest(8))

