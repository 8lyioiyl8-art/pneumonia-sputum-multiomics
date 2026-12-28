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

def rd(k):return table('out_'+k+'.tsv.gz')
r=[];review=[]
m=adj.join(l.set_index('row'),how='inner',rsuffix='X').reset_index(drop=True)
for k in 'tv lead conc n2 frac'.split():m[k]=m[k+'X']
func=table(B/'out_functions.tsv').set_index('id').name
for mo in ['POS','NEG']:
 keys=a.index[a.rep&(a['mode']==mo)];z=v[keys];z=((z-z.mean())/z.std()).where(ob[keys].eq(1))
 e=z.loc[d.j].values-z.loc[d.i].values
 d['real'+mo]=np.sqrt(np.nanmean(e**2,axis=1));d['complete'+mo]=np.sqrt((e[:,np.isfinite(e).all(0)]**2).mean(1))
 print('pairwise observed',mo,np.isfinite(e).sum(1).min(),np.isfinite(e).all(0).sum())
for k in ['paths','mapped','categories']:
 w=rd(k)
 if k=='paths':w=w[w.family=='added']
 if k=='categories':w=w[w.family=='switch']
 if k=='mapped':w=w[w.family=='pooled_raw']
 for u in w[w.q<=.05].itertuples():
  if k=='categories':
   t=d[d.gap!='13'].copy();keys=a.index[a.rep&(a['mode']==u.test)&(a[u.level]==u.feature)]
   z=v[keys];z=(z-z.mean())/z.std();e=(z.loc[t.j].values-z.loc[t.i].values)**2
   t['cls']=np.sqrt(e.mean(1))
   for tag,cv in [('conditional',tech+' bc top0 margin'),('medical',tech+' hx rx new unc top0 margin')]:
    review.append(model(t,'switch','cls',cv,'classes_'+tag,u.test,u.feature,True))
   continue
  t=m[m.f==u.feature].copy()
  if k=='paths':
   for tag,cov in [('retest',tech+' bc fc'),('own',tech+' bc fc frac'),('med',tech+' bc fc hx rx new unc'),('real',tech+' bc fc'),('quality',tech+' bc fc rich miss intensity')]:
    if tag=='real':t[u.y]=d.loc[d.gap!='13'].set_index(['adm','gap'])['real'+u.y].reindex(pd.MultiIndex.from_frame(t[['adm','gap']])).values
    else:t[u.y]=d.loc[d.gap!='13'].set_index(['adm','gap'])[u.y].reindex(pd.MultiIndex.from_frame(t[['adm','gap']])).values
    z=model(t,'tv',u.y,cov,'path_'+tag,u.y,u.feature,True)
    z['description']=func[u.feature];z['screen_q']=u.q
    z['all556_q']=u.q*556/416
    if tag=='retest':assert np.isclose(z['beta'],u.beta)
    review.append(z)
  else:
   t['peak']=abs(v.loc[t.j,u.test].values-v.loc[t.i,u.test].values)
   for tag,c in [('total',tech+' frac'),('composition',tech+' bc'),('both',tech+' frac bc')]:
    z=model(t,'tv','peak',c,'map_'+tag,u.test,u.feature,True);z['description']=func[u.feature]+' | '+str(a.at[u.test,'Name']);review.append(z)
rr=pd.DataFrame(review);gz(rr,'review')
print(rr[rr.family.isin(['path_retest','path_own','map_both','classes_conditional'])][['family','feature','test','description','beta','p','min_loo','max_loo','all556_q']].to_string(index=False))
# same set of pathways per admission, true within-admission switch-vs-retention, requiring both
u=d[d.gap!='13'].copy();q=l[l.row.isin(u.index)].copy();q['adm']=q.row.map(d.adm)
q=q[q.duplicated(['adm','f'],keep=False)];u[['tv','lead']]=q.groupby('row')[['tv','lead']].mean().reindex(u.index)
for y in ['lead','tv','bc','fc','POS','NEG']:
 t=u[u.state.isin(['early','late'])].pivot(index='adm',columns='switch',values=y).dropna()
 dif=t[1]-t[0];g=t.index.map(u.drop_duplicates('adm').set_index('adm').pat)
 r.append([y,t[0].mean(),t[1].mean(),sum(dif>0),*ci(dif.values,g.values)])
z=pd.DataFrame(r,columns=['y','same','switch','higher']+cc)
z['q']=bh(z.p);gz(z,'discordant');print(z.to_string(index=False))
# alternate formulation, admission-level contrasts
r=[];u0=d[d.gap!='13'].copy()
for mo in ['POS','NEG']:
 for lab in ['real','complete']:
  u[mo]=u[lab+mo]
  for x in ['tv','bc','fc']:
   r.append(model(diff(u),x,mo,'day age sex seq',lab,'triplet',extra=True))
for mo in ['POS','NEG']:
 for x in ['bc','tv','fc']:
  for tag,c in [('joint',tech+' hx rx new unc rich miss intensity'),('other',tech+' bc fc' if x=='tv'else tech+' tv')]:
   r.append(model(u0,x,mo,c,tag,'adjacent',extra=True))
for k in ['POS','NEG','lead','tv','norm']:
 t=u0.copy();t['bc2']=t.bc**2;t['bc3']=t.bc**3
 lo=t.groupby('switch').bc.quantile(.05).max();hi=t.groupby('switch').bc.quantile(.95).min()
 for tag,b in [('overlap',t[t.bc.between(lo,hi)]),('flex',t)]:
  r.append(model(b,'switch',k,base+tr(k)+' bc bc2 bc3 top0 margin',tag,'adjacent',extra=True))
print('overlap',lo,hi)
# correct contribution shares that exceed reported total are not forced to equal the latter; exclude those pathways for sensitivity
_,ss=loadp(B/'share.pkl')
valid={k for k,(_,_,_,s,t)in ss.items() if s<=1.0001*t}
ok=[(f,d.at[i,'i'])in valid and (f,d.at[i,'j'])in valid for i,f in zip(l.row,l.f)]
print('closure',len(ss)-len(valid),len(ok)-sum(ok))
u=u0.copy();u[['tv','lead']]=l[ok].groupby('row')[['tv','lead']].mean().reindex(u.index)
for x,y in [('switch','lead'),('bc','tv'),('tv','POS'),('tv','NEG')]:
 r.append(model(u,x,y,base+tr(y),'closed','adjacent',extra=True))
e=emit(r,'sensitivity')
print(e[['family','x','y','n','people','beta','q']].to_string(index=False))
# export inclusive denominators, mark non-estimable pairs
links=table(J/'out_E01pairs.tsv.gz');seen=rd('mapped').query("family=='pooled_raw'").set_index(['feature','test'])
tp=links.join(seen[['n','people','status','beta','p','q']],on=['f','id'])
tp['status']=tp.status.fillna('no-pair');tp['q237']=bh(tp.p)
tp['name']=tp.id.map(a.Name);tp['path']=tp.f.map(func)
gz(tp,'mapping_237')
w=rd('paths');w['full_q']=w.groupby('family').p.transform(lambda x:bh(x,556*len(x)//416))
w['path']=w.feature.map(func);gz(w,'paths_extended')
print('END REVIEW')
