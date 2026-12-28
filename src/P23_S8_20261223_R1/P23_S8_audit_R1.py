from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
J=Path.cwd().parent/'P23_S7_pool_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
exec(part('assoc',77,101))
def loadp(f):return pickle.load(open(f,'rb'))
a,v,ob,A=loadp(J/'pool.pkl')
h,co,firstids=loadp(B/'fxh2_private.pkl')
_,drug,_=loadp(B/'expos0.pkl')
adm,fr,cm,labs,er,ab,cult=loadp(B/'clin.pkl')
pair,px,po,pi=loadp(B/'unifiedP.pkl')
A['hx']=A.adm.map(h['main']['count'])
assert sha(J/'pool.pkl')=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
inputs=[B/f for f in 'assoc.py base.pkl strata.pkl fxh2_private.pkl expos0.pkl clin.pkl unifiedP.pkl fx_E01_membership.tsv'.split()]+[J/f for f in 'pool.pkl private_joined_dist.pkl out_E02check.tsv.gz out_E01pairs.tsv.gz'.split()]
def freeze():return {str(f.relative_to(W.parent)):sha(f)for f in inputs}

inputs.extend([B/'share.pkl',B/'gate.pkl'])

assert freeze()==json.loads(Path('freeze.json').read_text())
d=loadp('private_pairs.pkl')
l=loadp('private_long.pkl')
H=drug.drop(columns=['unknown'],errors='ignore')
hd=H.loc[d.i].set_axis(d.index);ht=H.loc[d.j].set_axis(d.index)
d['rx']=hd.eq(1).sum(1);d['new']=(hd.eq(0)&ht.eq(1)).sum(1);d['unc']=(hd.isna()|(hd.eq(0)&ht.isna())).sum(1)
d['r2']=(d.gap=='23').astype(int);d['r3']=(d.gap=='13').astype(int)
d['both']=d.margin.gt(.05)&d.margin2.gt(.05)
d['qmin']=np.minimum(ob.loc[d.i,a.rep].mean(1).values,ob.loc[d.j,a.rep].mean(1).values)
d['ms']=np.minimum(S.loc[d.i].notna().sum(1).values,S.loc[d.j].notna().sum(1).values)
d['stable']=l[l.f.isin(l.groupby('f').size().loc[lambda x:x>=.8*311].index)].groupby('row').tv.mean()
d['equal']=l[l.nsp>=2].groupby('row').tv.mean()
d['shareCt']=l.groupby('row').size()
adj=d[d.gap!='13'].copy()
def diff(t):
 a1=t[t.gap=='12'].set_index('adm');a2=t[t.gap=='23'].set_index('adm')
 ii=a1.index.intersection(a2.index);r=a2.loc[ii].copy()
 for k in 'day seq tv lead n2 conc bc fc POS NEG norm dom rich miss intensity load rx new unc frac shareCt multi stable'.split():
  r[k]=r[k]-a1.loc[ii,k]
 r['prior']=a1.loc[ii,'rx']
 r['nnew']=a1.loc[ii,'new']+a2.loc[ii,'new']
 r['nunc']=a1.loc[ii,'unc']+a2.loc[ii,'unc']
 return r.reset_index()
dd=diff(d)
def design(t,x,y,cov):
 cols=list(dict.fromkeys([x,y]+cov.split()+['pat']))
 tt=t[cols].replace([np.inf,-np.inf],np.nan).dropna()
 g=tt.pat.to_numpy();n=len(g);m=tt.pat.nunique()
 if n==0:return tt,None,'empty'
 if tt[x].nunique()<2 or tt[y].nunique()<2:return tt,None,'constant'
 if tt[x].nunique()==2 and tt.groupby(x).pat.nunique().min()<10:return tt,None,'group'
 C=np.column_stack([np.ones(n)]+[tt[k].values for k in cov.split() if tt[k].nunique()>1]).astype(float)
 Z=np.column_stack([C[:,0],tt[x],C[:,1:]]).astype(float)
 if m<max(20,5*Z.shape[1]):return tt,None,'size'
 if np.linalg.matrix_rank(Z)<Z.shape[1]:return tt,None,'rank'
 return tt,Z,'ok'
def model(t,x,y,cov,fam,tag,feature='',extra=False):
 u,z,reason=design(t,x,y,cov)
 r=dict(family=fam,test=tag,x=x,y=y,feature=feature,n=len(u),people=u.pat.nunique(),cov=cov,status=reason)
 if z is None:return r
 g=u.pat.values;out=u[y].to_numpy(dtype=float)
 f=fit(z,out[:,None],g)
 if f is None or not np.isfinite(f[0]).all():
  r['status']='unstable';return r
 r.update(zip(['beta','se','df','lo','hi','p'],f[0]))
 b=np.linalg.lstsq(z,out,rcond=None)[0];res=out-z@b
 zr=np.delete(z,1,axis=1);res0=out-zr@np.linalg.lstsq(zr,out,rcond=None)[0]
 r['std']=b[1]*np.std(z[:,1])/np.std(out);r['deltaR2']=(res0@res0-res@res)/np.sum((out-out.mean())**2);r['partialR2']=1-res@res/(res0@res0)
 if extra:
  loss=[0.,0.];bb=[]
  for i in np.unique(g):
   b=g!=i
   for k,zi in enumerate([zr,z]):
    est=np.linalg.lstsq(zi[b],out[b],rcond=None)[0]
    if k:bb.append(est[1])
    loss[k]+=np.sum((out[~b]-zi[~b]@est)**2)
  r.update(min_loo=min(bb),max_loo=max(bb),cv_gain=1-loss[1]/loss[0])
 return r
def emit(out,n,groups=['family']):
 w=pd.DataFrame(out)
 if 'p'in w:w['q']=w.groupby(groups,dropna=False).p.transform(bh)
 gz(w,n)
 return w
base='day age sex r2'
tech=base+' seq'
def tr(x):return ' seq' if x in ['POS','NEG']else ''

import zipfile,platform,scipy,subprocess
_,ss=loadp(B/'share.pkl')
assert len(d)==317 and len(adj)==213 and adj.pat.nunique()==104 and adj['switch'].sum()==69
checks=[];steady=[]
for row in l.itertuples():
 i,j=d.at[row.row,'i'],d.at[row.row,'j']
 z0,z1=ss[row.f,i],ss[row.f,j]
 u,w=z0[0],z1[0]
 tv=sum(abs(u.get(k,0)-w.get(k,0)) for k in set(u)|set(w))/2
 assert abs(tv-row.tv)<1.e-8
 checks.append(min(z0[3]/z0[4],z1[3]/z1[4])>=.5 and max(z0[3]/z0[4],z1[3]/z1[4])<=1.0001)
 steady.append(max(z0[3]/z0[4],z1[3]/z1[4])<=1.0001)
for col in ['lead','tv']:
 assert np.allclose(l.groupby('row')[col].mean(),d[col].dropna())
assert not d.duplicated(['adm','gap']).any()
def rd(k):return table('out_'+k+'.tsv.gz')
hold=[]
for flag,ok in [('primary',np.ones(len(l),bool)),('noOver',steady),('highShare',checks),('multi',l.nsp>=2)]:
 u=adj.copy();q=l[l.row.isin(u.index)&np.asarray(ok)].copy();q['adm']=q.row.map(d.adm)
 q=q[q.duplicated(['adm','f'],keep=False)]
 u[['lead','tv']]=q.groupby('row')[['lead','tv']].mean().reindex(u.index)
 piv=u.pivot(index='adm',columns='gap',values='switch')
 sub=piv[(piv['12']+piv['23'])==1].index
 for y in ['lead','tv']:
  t=u[u.adm.isin(sub)].pivot(index='adm',columns='switch',values=y).dropna()
  dif=t[1]-t[0];g=t.index.map(u.drop_duplicates('adm').set_index('adm').pat)
  if flag=='primary':
   ref=rd('discordant').set_index('y').loc[y]
   assert np.isclose(ref.beta,dif.mean()) and len(t)==23 and g.nunique()==23
  hold.append(dict(family='paired',test=flag,x='switch',y=y,n=len(t),people=g.nunique(),beta=dif.mean(),same=t[0].mean(),changed=t[1].mean(),higher=sum(dif>0),p=binomtest(sum(dif>0),sum(dif!=0)).pvalue))
 z=diff(u)
 for mo in ['POS','NEG']:
  hold.append(model(z,'tv',mo,'day age sex seq','contrib',flag,extra=True))
  hold.append(model(z,'tv',mo,'day age sex seq bc fc','extra',flag,extra=True))
for mo in ['POS','NEG']:
 for k in ['bc','fc','tv']:
  t=adj.dropna(subset=[k]).copy()
  t['rr']=t[k].rank(pct=True);t['resp']=t[mo].rank(pct=True)
  hold.append(model(t,'rr','resp',tech,'rank',mo,k,True))
w=emit(hold,'audit')
print(w[['family','test','y','n','people','beta','p','q']].to_string(index=False))
for s in ['overall','matched','paths','mapped','categories','protein','labs','sensitivity','audit']:
 w=rd(s)
 g=w.groupby('family').p.transform(bh)
 assert np.allclose(g,w.q,equal_nan=True)
b=rd('paths_extended');assert (b.query("family=='added'").full_q<=.05).sum()==3
assert rd('clinical_coverage').people.max()==12 and len(rd('mapping_237'))==237
assert rd('overall').status.eq('ok').all()
assert rd('protein').q.min()>.05 and rd('labs').q.min()>.05
files=sorted(W.glob('out_*.tsv.gz'))
lines=[]
for f in files:
 w=table(f);assert not set(['pat','adm','patient_id','sample_id','admission_id'])&set(w)
 assert not np.isinf(w.select_dtypes('number')).any().any()
 if 'family' in w:
  for family,t in w.groupby('family'):
   lines.append([f.name,family,len(t),t.p.count(),t.q.min()if 'q'in t else None,(t.q<=.05).sum()if 'q'in t else None])
 else:lines.append([f.name,'-',len(w),None,None,None])
pd.DataFrame(lines,columns=['file','family','rows','tested','minQ','n_Q05']).to_csv('index.tsv',sep='\t',index=False)
print('TABLES',len(files),len(lines))
Path('validation.txt').write_text('P23 supplementary S01-S06\nSample, estimand, FDR and structural checks passed.\nPython '+platform.python_version()+' pandas '+pd.__version__+' scipy '+scipy.__version__+' numpy '+np.__version__+'\nValidation job '+os.getenv('SLURM_JOB_ID')+'\n')
for tag,fs in [('Evidence',files+[W/'index.tsv',W/'validation.txt',W/'freeze.json']),('Code',sorted(W.glob('P23_S8_*.py'))+sorted(W.glob('P23_S8_*.log'))+[W/'freeze.json',W/'inputs.json',W/'validation.txt',W/'jobs.tsv'])]:
 fs=[p0 for p0 in fs if os.getenv('SLURM_JOB_ID') not in p0.name]
 name='P23_S8_'+tag+'_20261223_R1.zip'
 with zipfile.ZipFile(name,'x',compression=zipfile.ZIP_DEFLATED)as zz:
  for f in fs:zz.write(f,f.name)
  zz.writestr('SHA256SUMS.txt',''.join(sha(f)+'  '+f.name+'\n'for f in fs))
 with zipfile.ZipFile(name)as zz:assert zz.testzip()==None
 print(name,sha(Path(name)),len(fs))
print('END AUDIT')
