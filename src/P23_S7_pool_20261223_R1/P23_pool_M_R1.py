from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))

# P23, single final delivery; earlier objects for observation mask and identity checks only
files=[B/i for i in ('unifiedM.pkl','base.pkl','assoc.py','lmer5.py','clinical3.py','POSM01.tsv','NEGM01.tsv','bc.pkl')]
ann=[];val=[];msk=[]
for mo,n in [('POS',829),('NEG',816)]:
 fn=MD/('meta.data_'+mo.lower()+'_norm.tsv'); files.append(fn)
 t=table(fn).set_index('ID')
 sub,h,e=pickle.load(open(B/'unifiedM.pkl','rb'))[mo]
 assert t.shape==(n,373) and len(sub)==343 and sub.name.is_unique and sub.sample_id.is_unique
 ids=sub.dropna(subset=['i']).set_index('i').sort_index()
 assert ids.index.tolist()==U and ids.sample_id.equals(A.s) and ids.name.is_unique
 if mo=='POS':r=ids
 else:assert (r.name==ids.name).all()
 vv=pd.concat([a[2] for a in e.values()],axis=1)
 oo=pd.concat([a[1] for a in e.values()],axis=1)
 assert t.index.equals(h.index) and np.allclose(t[sub.name],vv[sub.name],rtol=1e-9)
 assert np.isfinite(t.values).all() and t.min().min()>0 and h.aligned.all()
 qc=t[t.columns.difference(sub.name)];assert qc.shape[1]==30
 v=t[ids.name].T.set_axis(A.index)
 o=oo[ids.name].T.set_axis(A.index);assert o.isin([0.,1.]).all().all()
 h=h.copy();h['mode']=mo;h['core']=o.mean();h['qc']=qc.std(axis=1)/qc.mean(axis=1)
 h['ok']=(h.core>=.5)&(h.qc<=.30)
 ann.append(h);val.append(np.log10(v));msk.append(o)
a=pd.concat(ann);v=pd.concat(val,axis=1);ob=pd.concat(msk,axis=1)
assert a.index.is_unique and v.shape==(340,1645) and v.index.equals(ob.index) and v.columns.equals(ob.columns)
assert (A.pat.nunique(),A.adm.nunique())==(110,121) and not A.duplicated(['adm','rnd']).any()
a['key']=a['InChI Key'].where(a['InChI Key'].str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]',na=False),pd.Series(a.index,index=a.index))
a['rep']=a.index.isin(a[a.ok].sort_values(['core','qc','Total score'],ascending=[False,True,False],kind='stable').drop_duplicates('key').index)
a['Super_Class']=a.Super_Class.fillna('Unclassified').replace('','Unclassified')
A['seq']=r.order.astype(float)-r.order.astype(float).mean()
assert A[['age','sex','off','seq']].notna().all().all()
print('cohort',A.rnd.value_counts().to_dict(),A.pat.nunique(),A.adm.nunique(),a.groupby('mode')[['ok','rep']].sum(),flush=True)
for gap,i,j in spans(A):
 both=ob.loc[i].set_axis(j)*ob.loc[j]
 a['pair'+gap]=both.sum();a['people'+gap]=both.groupby(A.pat).max().sum()
 print(gap,len(j),A.loc[j].pat.nunique())
gz(a.rename_axis('id').reset_index(),'M08')
gz(a[a.rep].groupby(['mode','Super_Class']).size().reset_index(name='representatives'),'C01classes')
Path('inputs.sha256').write_text(''.join(sha(f)+'  '+str(f)+'\n' for f in files))
pickle.dump((a,v,ob,A),open('pool.pkl','wb'))
print('FROZEN')
ds=[];rs=[];contr=[];co=[];rawdist={}
for h in ['R1','R2','R3']:
 ids=A.index[A.rnd==h];real=v.loc[ids].where(ob.loc[ids]>0);t=v.loc[ids]
 ds.append(pd.DataFrame(dict(rnd=h,n=len(ids),patients=A.loc[ids].pat.nunique(),observed=real.count(),people=real.groupby(A.pat).count().gt(0).sum(),mean_equal=real.groupby(A.pat).mean().mean(),median=real.median(),q25=real.quantile(.25),q75=real.quantile(.75),processed=t.median(),p25=t.quantile(.25),p75=t.quantile(.75),imputed_fraction=1-real.count()/len(ids))).rename_axis('id').reset_index())
gz(pd.concat(ds),'C01')
tri=A.reset_index().pivot(index='adm',columns='rnd',values='i').dropna();assert len(tri)==98
i,j,l=tri.values.T
s=v.where(ob>0);d=s.loc[j].values-s.loc[i].values;e=s.loc[l].values-s.loc[j].values
o=pd.DataFrame(dict(n=len(i),measured=np.isfinite(e+d).sum(0),up=((d>0)&(e>0)).sum(0),down=((d<0)&(e<0)).sum(0),peak=((d>0)&(e<0)).sum(0),valley=((d<0)&(e>0)).sum(0),flat=(((d==0)|(e==0))&np.isfinite(e+d)).sum(0),end=np.nanmedian(e+d,axis=0)),index=v.columns)
assert (o.measured==o[['up','down','peak','valley','flat']].sum(axis=1)).all()
gz(o.rename_axis('id').reset_index(),'C04')
params=pd.DataFrame(dict(mean=v.mean(),sd=v.std(),median=v.median(),mad=(v-v.median()).abs().median()))
gz(params.rename_axis('id').reset_index(),'C02params')
for mode,zz in a[a.rep].groupby('mode'):
 for lab,ix in [('all',zz.index)]+list(zz.groupby('Super_Class').groups.items()):
  for typ in ['standard','robust','observed80','all_ions']:
   if typ=='all_ions':
    if lab!='all':continue
    ix0=a.index[(a['mode']==mode)&a.ok]
   else:ix0=ix
   if typ=='observed80':ix0=ix0[a.loc[ix0].core>=.8]
   if not len(ix0):continue
   w=v[ix0];w=(w-w.mean())/w.std() if typ!='robust' else (w-w.median())/(w-w.median()).abs().median().replace(0,np.nan)
   w=w.dropna(axis=1)
   if not w.shape[1]:continue
   if typ=='observed80':w=w.where(ob[w.columns]>0)
   def dist(i,j):return np.sqrt(((w.loc[i].values-w.loc[j].values)**2).mean(axis=1))
   def stat(b,ix):return ci(b,A.loc[ix,'pat']) if np.isfinite(b).sum()>1 else [np.isfinite(b).sum(),np.isfinite(b).sum()]+[np.nan]*8
   for gap,ii,jj in spans(A):
    b=dist(ii,jj);contr.append([mode,lab,w.shape[1],typ,gap,*stat(b,ii)])
    if lab=='all' and typ=='standard':rawdist[0,mode,gap]=pd.Series(b,index=jj)
   for gap,b in [('23-12',dist(j,l)-dist(i,j)),('13-12',dist(i,l)-dist(i,j))]:
    contr.append([mode,lab,w.shape[1],typ,gap,*stat(b,i)])
gz(pd.DataFrame(contr,columns=['mode','category','features','scale','gap']+cc),'C02')
pickle.dump(rawdist,open('dist.pkl','wb'))
exec(part('assoc',77,101))
exec(part('clinical3',187,204).replace("open('bc.pkl'","open(B/'bc.pkl'").replace("gz(o,'E02')","gz(o.drop(columns='batch'),'E02')"))
print(o[['mode','layer','gap','patients','beta','q']].to_string(index=False))
print('END M C01 C02 C04 E02')
