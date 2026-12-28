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

import bz2
from collections import defaultdict
def get(n):return pd.read_csv('fx_E01_'+n+'.tsv',sep='\t',keep_default_na=False)
def out(t,n):t.to_csv('fx_E01_'+n+'.tsv',sep='\t',index=False)
p=get('peaks');o=get('links');r=get('reactions');c=get('participants');m=get('membership')
ec=defaultdict(set)
f=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/restored/f08dd9b2/lib/python3.10/site-packages/humann/data/pathways/metacyc_reactions_level4ec_only.uniref.bz2'
with bz2.open(f,'rb')as inf:
 for line in inf:
  a,b=line.split(b'\t',2)[:2]
  if re.fullmatch(rb'[0-9]+\.[0-9]+\.[0-9]+\.[0-9]+',b):ec[a.decode()].add(b.decode())
r['EC']=r.reaction.map(lambda x:';'.join(sorted(ec[x])))
r['gap']=np.select([r.equation=='',r.participants==0,r.resolved<r.participants],['no_equation','no_role','partial_ID'],default='mapped')
out(r,'reaction_review')
print('EC',r.EC.ne('').sum(),r.gap.value_counts().to_dict())
c=c.drop_duplicates(['reaction','metacyc_compound','mnx','side'])
z=o.merge(c[['reaction','metacyc_compound','mnx','key','choices','side','name']].rename(columns={'metacyc_compound':'compound','mnx':'mid','key':'ref_key','name':'ref_name'}),on=['reaction','compound','mid','side'],validate='m:1')
z['tier']=np.select([z.same_key,(z.status=='id_check_form')&(z.choices==1)&(z.key.str.len()==27)&(z.ref_key.str.len()==27)&(z.key.str[:-1]==z.ref_key.str[:-1])&(z.key!=z.ref_key)&z.ID.isin(p[p.aligned].ID),z.status.isin(['conflict','ambiguous']),z.status=='id_only'],['exact','proton_only','conflict_or_multiple','id_no_structure'],default='form_unverified')
z=z.merge(m.groupby(['pathway','reaction'],as_index=False).optional.min(),on=['pathway','reaction'],validate='m:1')
z=z.merge(r[['reaction','EC']],on='reaction',validate='m:1')
out(z,'checked_links')
print('link sizes',z.groupby('tier').agg(rows=('ID','size'),peaks=('ID','nunique'),key=('key','nunique'),rxn=('reaction','nunique'),pwy=('pathway','nunique')).to_string())
print('both',z[z.tier.isin(['exact','proton_only'])][['ID','key','reaction','pathway']].nunique().to_dict())
print('strict',z[z.tier=='exact'].groupby('role').size().to_dict())
print('conflicts',z[z.tier=='conflict_or_multiple'].name.unique()[:5])
print('missing',list(r[r.equation==''].reaction)[:10])
print('examples',z[z.name.isin(['L-METHIONINE','L-ARGININE','Palmitic Acid','L-Tyrosine','L-Aspartic acid','Cytidine'])].groupby(['name','tier']).agg(p=('pathway','nunique'),r=('reaction','nunique')).to_string())
p['result']=p.ID.map(z.groupby('ID').tier.agg(lambda a:'+'.join(sorted(set(a))))).fillna(np.nan) if False else p.ID.map(z.groupby('ID').tier.agg(lambda a:'+'.join(sorted(set(a))))).fillna('no_link')
out(p,'identity')
assert len(z)==len(o) and len(r)==2340 and p.ID.nunique()==1645

