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

r=[]
def test(t,x,y,c,f,tag='primary'):
 r.append(model(t,x,y,c,f,tag,extra=True))
for x,y in [('bc','tv'),('switch','lead'),('dom','conc'),('bc','lead'),('switch','tv'),('switch','n2')]:
 test(adj,x,y,base,'S01')
for x,y in [('bc','fc'),('bc','norm'),('tv','fc'),('tv','norm'),('tv','frac')]:
 test(adj,x,y,base,'S02')
for y in ['POS','NEG']:
 for x in ['tv','conc','n2','lead']:
  test(adj,x,y,tech,'S03simple')
  test(adj,x,y,tech+' bc fc','S03extra')
 for x,c in [('bc','fc'),('fc','bc')]:
  test(adj.dropna(subset=['tv']),x,y,tech+' '+c+' tv','S03shared')
 for x in ['bc','fc','tv']:
  for name,t,c in [('replicate',dd,'day age sex seq'),('first',dd[dd['first']==1],'day age sex seq'),('medical',dd,'day age sex seq hx prior nnew nunc'),('quality',dd,'day age sex seq rich miss intensity'),('pooledmedical',adj,tech+' hx rx new unc'),('pooledstrict',adj,tech+' hx pre added'),('pooledquality',adj,tech+' rich miss intensity'),('ends',d[d.gap=='13'],'day age sex seq'),('first_adj',adj[adj['first']==1],tech)]:
   test(t,x,y,c,'S04_'+name,name)
for y in ['tv','lead','POS','NEG','fc','norm','conc','n2']:
 for name,t,c in [('crude',adj,base+tr(y)),('initial',adj,base+tr(y)+' top0 margin'),('clear',adj[adj.both],base+tr(y)),('magnitude',adj,base+tr(y)+' bc'),('medical',adj,base+tr(y)+' hx rx new unc')]:
  test(t,'switch',y,c,'S05_'+name,name)
for tag,t,x in [('multi',adj,'multi'),('common80',adj,'stable'),('min20',adj[adj.cnt>=20],'tv'),('min100',adj[adj.cnt>=100],'tv'),('first',adj[adj['first']==1],'tv'),('all',d,'tv'),('ends',d[d.gap=='13'],'tv'),('difference',dd,'tv')]:
 c=('day age sex' if tag in ['ends','difference'] else base)+(' r3'if tag=='all' else '')
 test(t,'bc',x,c,'a_'+tag,tag)
 for k in ['POS','NEG']:test(t,x,k,c+' seq bc fc','b_'+tag,tag)
for x in ['tv','lead','conc','n2']:
 test(adj,'bc',x,base+' shareCt rich load','share_support')
for y in ['POS','NEG']:
 test(adj,'tv',y,tech+' bc fc shareCt hx rx new unc','joint_adjust')
 test(adj,'tv',y,tech+' bc norm','normalized')
for t,tag in [(adj,'adjacent'),(dd,'difference')]:
 for y in ['POS','NEG']:
  for x in ['bc','fc']:
   b=t.dropna(subset=[x,y]);u=b[[x,y]].copy()
   u['sign']=np.sign(u[x]*u[y])
   print('sign',tag,x,y,len(u),u.sign.value_counts().to_dict())
o=emit(r,'overall')
ref=table(J/'out_E02check.tsv.gz')
for _,e in o[(o.test=='replicate')&(o.x!='tv')].iterrows():
 ref0=ref[(ref.set=='same_admission_difference')&(ref.layer==('species' if e.x=='bc' else 'function'))&(ref['mode']==e.y)].iloc[0]
 assert np.isclose(e.beta,ref0.beta)
print(o.groupby('status').size())
print(o[o.family.isin(['S01','S02','S03extra','S05_initial','S04_medical'])][['family','x','y','n','people','beta','std','q','cv_gain']].to_string(index=False))
summ=[]
for name,t in [('switch',adj),('state',d[d.gap=='13']),('gap',d),('same',dd)]:
 for group,w in (t.groupby(name) if name!='same' else [('all',t)]):
  for k in 'bc fc norm tv lead n2 conc POS NEG'.split():
   v0=w.dropna(subset=[k]);summ.append([name,group,k,len(v0),v0.pat.nunique(),v0[k].mean(),*v0[k].quantile([.25,.5,.75])])
gz(pd.DataFrame(summ,columns='analysis group y pairs people mean p25 median p75'.split()),'summary')
print('END OVERALL')
