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

_,pp=loadp(B/'gate.pkl')
P0=px.loc[pp.primary].T;Pobs=po.loc[pp.primary].T
labs=labs.reindex(A.index).astype(float)
host=[];cover=[];cat=[]
targets=['bc','fc','tv','POS','NEG']
for k in labs:
 t=adj.copy()
 t['dy']=labs.loc[t.j,k].values-labs.loc[t.i,k].values
 t=t[t.dy.notna()].copy()
 cover.append([k,len(t),t.pat.nunique(),t[t['switch']==0].pat.nunique(),t[t['switch']==1].pat.nunique()])
 if t.pat.nunique()<20:continue
 for x in targets+['switch']:
  for y in ['dy','magnitude']:
   t['magnitude']=abs(t.dy)
   host.append(model(t,x,y,base+tr(x),'lab_'+y,'adjacent',k))
gz(pd.DataFrame(cover,columns='lab n people no yes'.split()),'clinical_coverage')
print('max repeat',sorted(cover,key=lambda x:-x[2])[:3])
# earliest R1, no patient duplicated
protein=[];support=[]
src=pair.set_index('i').src.astype(str).eq('91003').astype(float)
for g in ['12','13']:
 b=d[d.gap==g].copy()
 for k in labs:
  t=b.copy();t['lab']=labs.loc[t.i,k].values
  t=t.dropna(subset=['lab']).sort_values('i',key=lambda x:x.map(A.day)).drop_duplicates('pat')
  if len(t)<20:continue
  for y in targets:
   host.append(model(t,'lab',y,'day age sex'+tr(y),'baseline',g,k))
 t=b[b.i.isin(P0.index)].sort_values('i',key=lambda x:x.map(A.day)).drop_duplicates('pat').copy()
 t['src']=t.i.map(src)
 assert t.src.notna().all()
 for k in P0.columns:
  t['protein']=P0.loc[t.i,k].values;t['obs']=Pobs.loc[t.i,k].values
  for y in targets:
   u=t.dropna(subset=[y]);obs=u[u.obs==1]
   if len(obs)<.5*len(u):continue
   cv='day age sex src'+tr(y)
   r=model(u,'protein',y,cv,'protein',g,k);r['gene']=pi.loc[k,'Gene_Name'];r['observed']=len(obs)
   if r.get('p',1)<.05:
    e=model(obs,'protein',y,cv,'obs',g,k)
    for key in ['beta','lo','hi','p','status']:r['obs_'+key]=e.get(key)
   protein.append(r)
 print('protein',g,len(t),len(protein),flush=True)
for o,name in [(protein,'protein'),(host,'labs')]:
 if not o:continue
 w=emit(o,name);print(name,w.groupby('family').agg(total=('p','size'),ok=('p','count'),minq=('q','min'),hits=('q',lambda x:(x<=.05).sum())))
for label in ['Super_Class','Class']:
 for mo in ['POS','NEG']:
  for k,u in a[a.rep&(a['mode']==mo)].groupby(label):
   if len(u)<5:continue
   z=v[u.index];z=(z-z.mean())/z.std();t=adj.copy()
   t['met']=np.sqrt(((z.loc[t.i].values-z.loc[t.j].values)**2).mean(1))
   for x,cv,tag in [('switch',tech+' top0 margin','switch'),('tv',tech,'contribution'),('tv',tech+' bc fc','extra')]:
    r=model(t,x,'met',cv,tag,mo,k);r.update(level=label,peaks=len(u));cat.append(r)
w=emit(cat,'categories')
print(w.groupby('family').agg(ok=('p','count'),minq=('q','min'),hits=('q',lambda x:(x<=.05).sum())))
print('END HOST')
