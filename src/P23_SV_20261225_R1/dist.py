exec(open('common.py').read())
q=l[l.row.isin(adj.index)].copy();q['adm']=q.row.map(d.adm)
q=q[q.duplicated(['adm','f'],keep=False)]
u=adj.copy();u[['tv','lead']]=q.groupby('row')[['tv','lead']].mean().reindex(u.index)
du=diff(u)
res=[]
for fam,t,bas,clin in [('delta_shared',du,'day age sex seq','hx prior nnew nunc'),('delta_each',dd,'day age sex seq','hx prior nnew nunc'),('adjacent',adj,tech,'hx rx new unc')]:
 lockt=t.dropna(subset=('bc fc tv POS NEG rich miss intensity '+bas+' '+clin).split()).copy()
 for mo in ['POS','NEG']:
  for x in ['tv','bc','fc']:
   for tag,c in [('univ',''),('addBC','bc'),('addFC','fc'),('joint','bc fc'),('clinical','bc fc '+clin),('quality','bc fc rich miss intensity'),('combined','bc fc rich miss intensity '+clin)]:
    if x!='tv' and tag not in ['univ','joint','combined']:continue
    cov=' '.join([k for k in (bas+' '+c+(' tv' if x!='tv' and tag!='univ' else '')).split() if k!=x])
    for lab,bx in [('all',t),('common',lockt)]:
     z=model(bx,x,mo,cov,fam,tag,lab,True);res.append(z)
     if z['status']=='ok' and x=='tv' and tag in ('joint','combined','univ'):
      uu,Z,_=design(bx,x,mo,cov); xx=uu[x].values;yy=uu[mo].values
      Q=np.delete(Z,1,1)
      def resid(y):return y-Q@np.linalg.lstsq(Q,y,rcond=None)[0]
      gg=np.unique(uu.pat,return_inverse=True)[1];sc=np.bincount(gg,resid(xx)*resid(yy))
      z['wildP']=(1+sum(abs((np.random.default_rng(20261225).integers(0,2,(9999,len(sc)))*2-1)@sc)>=abs(sum(sc))-1e-10))/10000
      z['residual_x_sd']=resid(xx).std()
      z['xmin']=xx.min();z['xmax']=xx.max()
r=reg(res,'C01_models')
print(r[(r.feature=='common')&(r.x=='tv')&(r.test.isin(['univ','joint','combined']))][['family','test','y','n','people','beta','lo','hi','q','deltaR2','cv_gain']].round(5).to_string(index=False))
res=[]
for fam,t in [('each',adj),('common',u)]:
 z=t.dropna(subset=['tv','bc','fc','POS','NEG']).copy()
 z=z[z.duplicated('adm',keep=False)].copy()
 for k in ['tv','bc','fc','day','seq']:
  z[k+'M']=z.groupby('adm')[k].transform('mean');z[k+'W']=z[k]-z[k+'M']
 for tag,co0 in [('base','dayM dayW seqM seqW r2 age sex'),('joint','dayM dayW seqM seqW r2 age sex bcM bcW fcM fcW')]:
  for y in ['POS','NEG']:
   for x,cov in [('tvW','tvM'),('tvM','tvW'),('tvM','tv')]:
    res.append(model(z,x,y,co0+' '+cov,fam,tag,('contrast' if cov=='tv' else x),True))
reg(res,'C02_decompose')
rng=np.random.default_rng(20261225)
res=[]
for mo in ['POS','NEG']:
 keys=a.index[a.rep&(a['mode']==mo)]
 z=v[keys];z=((z-z.mean())/z.std()).where(ob[keys].eq(1))
 e=z.loc[u.j].values-z.loc[u.i].values
 for tag,rms in [('both',np.sqrt(np.nanmean(e**2,axis=1))),('complete',np.sqrt((e[:,np.isfinite(e).all(0)]**2).mean(1)))]:
  t=u.copy();t[mo]=rms
  for x in ['bc','fc','tv']:
   for cov in ['day age sex seq','day age sex seq bc fc'] if x=='tv' else ['day age sex seq']:
    res.append(model(diff(t),x,mo,cov,'observed',tag,extra=True))
reg(res,'C03_observed')
v1=du.copy();v1['patient']=v1.pat.map(pid);v1['stay']=v1.adm.map(eid)
for lab,zz in [('12','left'),('23','right')]:
 o=u[u.gap==lab].set_index('adm')
 for k in 'day seq rich miss intensity qmin tv bc fc POS NEG'.split():v1[zz+k]=v1.adm.map(o[k])
v1['each']=v1.adm.map(dd.set_index('adm').tv)
save(v1[['patient','stay','each','tv','bc','fc','POS','NEG']+[k for k in v1 if k.startswith(('left','right'))]],'C04_deltas')
rr=[]
for tag,w in [('adjacent',adj),('shared',u.dropna(subset=['tv']))]:
 lo=w.groupby('switch').bc.quantile(.05).max();hi=w.groupby('switch').bc.quantile(.95).min()
 for k in ['tv','lead','POS','NEG','fc','bc']:
  for tag2,g,cv in [('all',w,''),('common_bc',w[w.bc.between(lo,hi)],' bc')]:
   if k=='bc' and cv:continue
   r=model(g,'switch',k,base+tr(k)+cv,tag,tag2,extra=True)
   r.update(overlap_low=lo,overlap_high=hi);rr.append(r)
reg(rr,'C05_overlap')
