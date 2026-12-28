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

from collections import defaultdict
mp=defaultdict(list)
for n,s in N.items():mp[s].append(n)
S0=S.fillna(0);rank=S0.idxmax(axis=1)
_,ss=loadp(B/'share.pkl')
# composition among taxa uniquely matched by name; where at least 80% of attributed contribution mapped on both sides
tx={s:k[0] for s,k in mp.items() if len(k)==1}
tax={i:dict(zip(s.index,s.values)) for i,s in S.iterrows() for s in [s.dropna()]}
data=[]
def tv0(a,b):
 return 1-sum(min(x,b.get(k,0)) for k,x in a.items())
def norm(z):
 tot=sum(z.values())
 return {k:v0/tot for k,v0 in z.items()} if tot>0 else {}
for z in l.itertuples():
 i,j=d.at[z.row,'i'],d.at[z.row,'j'];a1=ss[z.f,i][0];a2=ss[z.f,j][0]
 absent=set([N[rank[i]],N[rank[j]]])
 u,w=[norm({k:c for k,c in e.items() if k not in absent})for e in (a1,a2)]
 q=tv0(u,w) if u and w else np.nan
 sub=set(a1)|set(a2);sub=[k for k in sub if k in tx and (tx[k] in tax[i] or tx[k] in tax[j])]
 m1,m2=[{k:z0.get(k,0) for k in sub} for z0 in [a1,a2]]
 f1,f2=[norm({k:tax[h].get(tx[k],0) for k in sub})for h in (i,j)]
 if min(sum(m1.values()),sum(m2.values()))>=.8 and f1 and f2:
  data.append([q,tv0(norm(m1),norm(m2)),tv0(f1,f2)])
 else:data.append([q,np.nan,np.nan])
l[['without','actual','expected']]=pd.DataFrame(data)
for k in ['without','actual','expected']:
 d[k]=l.groupby('row')[k].mean()
for k in ['without','actual']:
 d[k+'n']=l.groupby('row')[k].count()
b=d[d.gap!='13'].copy()
res=[]
for x,y,cv in [('bc','without',base),('switch','without',base),('expected','actual',base),('bc','actual',base+' expected'),('switch','lead',base+' bc'),('switch','tv',base+' bc')]:
 res.append(model(b,x,y,cv,'mapping','all',extra=True))
for y in ['POS','NEG']:
 for x,c in [('actual','expected'),('actual','expected bc fc'),('without','bc fc')]:
  res.append(model(b,x,y,tech+' '+c,'more',c,extra=True))
for col in ['lead','tv']:
 for tag,t in [('multi',l[l.nsp>=2]),('broad',l[l.f.isin(l.groupby('f').size().loc[lambda x:x>=.8*311].index)]),('strict',l[l.cover.between(.5,1)])]:
  t0=b.copy();t0['value']=t.groupby('row')[col].mean()
  res.append(model(t0,'switch','value',base,'support',tag,col,True))
# contrasts by patient and matched pathways across all three rounds
ss0=l[l.row.isin(b.index)].copy();ss0['adm']=ss0.row.map(d.adm);ss0['gap']=ss0.row.map(d.gap)
same=ss0[ss0.duplicated(['adm','f'],keep=False)]
m=same.groupby('row')[['tv','lead','frac']].mean()
u=b.copy();u[['tv','lead','frac']]=m.reindex(b.index)
du=diff(u);r=b.pivot(index='adm',columns='gap',values='switch')
du['swDelta']=du.adm.map(r['23']-r['12'])
for y in ['lead','tv','fc','norm','bc','POS','NEG']:
 res.append(model(du,'swDelta',y,'day age sex'+tr(y),'within','consecutive',extra=True))
for x,y in [('bc','tv'),('tv','fc'),('tv','POS'),('tv','NEG'),('bc','fc')]:
 res.append(model(du,x,y,'day age sex'+tr(y),'within2','consecutive',extra=True))
print('within',du.swDelta.value_counts(),same.shape)
o=emit(res,'matched')
print(o[['family','test','feature','x','y','people','n','beta','q','deltaR2','cv_gain']].to_string(index=False))
print(b[['actualn','withoutn']].describe())
# Pair level observed comparisons, leave patient out and within design sign permutation of residuals
res=[];rng=np.random.default_rng(20261223)
for name,t in [('primary',dd),('first',dd[dd['first']==1]),('medical',dd),('quality',dd)]:
 for y in ['POS','NEG']:
  for x in ['bc','fc','tv']:
   c='day age sex seq'+{'primary':'','first':'','medical':' hx prior nnew nunc','quality':' rich miss intensity'}[name]
   u,Z,ss=design(t,x,y,c)
   g=np.unique(u.pat,return_inverse=True)[1]
   Y=u[y].values;C=np.delete(Z,1,axis=1)
   def resid(u):return u-C@np.linalg.lstsq(C,u,rcond=None)[0]
   U0=resid(u[x].values);V0=resid(Y)
   z=np.bincount(g,weights=U0*V0)
   perm=(rng.integers(0,2,(9999,len(z)))*2-1)@z
   pv=(1+(abs(perm)>=abs(z.sum())-1e-12).sum())/10000
   res.append(dict(family=name,x=x,y=y,n=len(u),patients=len(z),p=pv,consistent=int((u[x]*u[y]>0).sum()),same_sign=(u[x]*u[y]>0).mean()))
print(emit(res,'wild').head(6).to_string(index=False))
print('END MATCHED')
