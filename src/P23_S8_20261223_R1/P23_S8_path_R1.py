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

m=adj.join(l.set_index('row'),how='inner',rsuffix='X').reset_index(drop=True)
for k in 'tv lead conc n2 frac'.split():m[k]=m[k+'X']
res=[];summary=[];direct=[]
links=table(J/'out_E01pairs.tsv.gz')
for f,t in m.groupby('f'):
 for x,y,tag,cv in [('bc','tv','composition',base),('switch','lead','change',base),('tv','frac','abundance',base),('switch','tv','turn',base),('dom','conc','dominance',base)]:
  res.append(model(t,x,y,cv,tag,'all',f))
 for y in ['POS','NEG']:
  for tag,cv in [('met',tech),('added',tech+' bc fc')]:
   res.append(model(t,'tv',y,cv,tag,'all',f))
 for k in links.loc[links.f==f,'id']:
  for flag in ['pooled','observed']:
   b=t.copy()
   s=v[k] if flag=='pooled' else v[k].where(ob[k].eq(1))
   b['peak']=abs(s.loc[t.j].values-s.loc[t.i].values)
   for tag,cv in [('raw',tech),('extra',tech+' frac bc')]:
    direct.append(model(b,'tv','peak',cv,flag+'_'+tag,k,f))
 summary.append([f,len(t),t.pat.nunique(),t.tv.mean(),t.tv.median(),t.lead.mean(),t.frac.median(),t.fold.median(),t.n2.mean(),t.conc.mean(),(t.t1-t.t0).mean()])
s=pd.DataFrame(summary,columns='function n people tvMean tvMedian lead fracMedian foldMedian n2Abs topAbs topChange'.split())
gz(s,'path_summary')
for records,nn in [(res,'paths'),(direct,'mapped')]:
 o=emit(records,nn)
 print(nn,o.groupby('family').agg(total=('p','size'),ok=('p','count'),hits=('q',lambda x:x.le(.05).sum()),minQ=('q','min')).to_string())
print('maps',len(links),links.f.nunique(),len(set(links.f)&set(m.f)),len(m))
# Equal weight per paired comparison; multiple tolerances descriptive only.
summ=[]
for tol in [1.10,1.25,1.50,2]:
 for cut in [.25,.5,.75]:
  b=m[m.fold.notna()].copy()
  b['near']=b.fold.le(np.log2(tol));b['large']=b.tv.ge(cut)
  b['joint']=b.near&b.large
  b['leadnear']=b.lead.where(b.near);b['leadfar']=b.lead.where(~b.near)
  b['turnnear']=b.large.where(b.near).astype(float)
  b['turnfar']=b.large.where(~b.near).astype(float)
  for k in ['near','large','joint','leadnear','leadfar','turnnear','turnfar']:
   ss=b.groupby(['adm','gap','pat'])[k].mean().dropna()
   summ.append([tol,cut,k,b[k].count(),b[k].sum(),*ci(ss.values,ss.index.get_level_values('pat'))])
z=pd.DataFrame(summ,columns=['tol','threshold','what','valid','events']+cc)
gz(z,'bands')
print(z[(z.tol==1.25)&(z.threshold==.5)].to_string(index=False))
print('END PATHS')
