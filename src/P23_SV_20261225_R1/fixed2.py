exec(open('common.py').read())
g=l[l.row.isin(adj.index)].merge(adj[['pat','adm','i','j','day','bc','r2','first']],left_on='row',right_index=True).dropna(subset=['fold']).copy()
g['start']=[np.log2(F.at[i,f]) for f,i in zip(g.f,g.i)]
g['end']=[np.log2(F.at[i,f]) for f,i in zip(g.f,g.j)]
g['mid']=(g.start+g.end)/2
g['ne']=np.log2(g.n0);g['endne']=np.log2(g.n1);g['midne']=(g['ne']+g.endne)/2
g['top10']=10*g.t0;g['similar']=(g.fold<=np.log2(1.25)).astype(float)
g['cov0']=[ss[f,i][3]/ss[f,i][4] for f,i in zip(g.f,g.i)]
g['cov1']=[ss[f,i][3]/ss[f,i][4] for f,i in zip(g.f,g.j)]
g['covm']=(g.cov0+g.cov1)/2
assert np.allclose(abs(g.start-g.end),g.fold)
g['wide']=g.groupby('f').row.transform('size')>=.8*len(adj.dropna(subset=['fc']))
g['eligible']=(g.groupby('f').pat.transform('nunique')>=10)&(g.groupby('f').ne.transform('std')>1e-6)
save(g.groupby('f').agg(events=('row','size'),patients=('pat','nunique'),eligible=('eligible','max'),wide=('wide','max'),meanFold=('fold','mean'),minNe=('n0','min'),maxNe=('n0','max'),sd=('ne','std'),coverage=('cover','median')).reset_index(),'B05_support')
tab=[]
for x in adj.dropna(subset=['fc']).itertuples():
 r=F.loc[x.i].gt(0);s=F.loc[x.j].gt(0)
 tab.append([pid[x.pat],eid[x.adm],x.gap,int((~r&~s).sum()),int((r&~s).sum()),int((s&~r).sum()),int((r&s).sum()),int((g.row==x.Index).sum())])
save(pd.DataFrame(tab,columns='patient stay gap neither lost gained detected_both attributed_both'.split()),'B06_detection')
print('eligible',g.shape,g.eligible.sum(),g.f.nunique(),g.cover.describe())
def estimate(w,unit,tag,x='ne',y='fold',ref='start',cover='cov0'):
 w=w.copy();cols=[x,ref,'day',cover,'bc','r2',y]
 Z=w[cols].values.astype(float)
 ff,paths=pd.factorize(w.f);ii,people=pd.factorize(w.pat);n=len(people)
 freq=np.bincount(ii)
 wt=np.ones(len(ii)) if unit=='event' else 1/freq[ii] if unit=='patient' else 1/np.bincount(ff)[ff]
 def est(j):
  q=wt*j[ii];nn=np.bincount(ff,q);tot=np.array([np.bincount(ff,q*z)for z in Z.T]);G=Z.T@(q[:,None]*Z)-(tot/np.where(nn,nn,1))@tot.T
  return np.linalg.solve(G[:-1,:-1],G[:-1,-1])[0]
 obs=est(np.ones(n))
 rng=np.random.default_rng(20261225)
 rep=np.array([est(z)for z in rng.multinomial(n,[1/n]*n,1200)])
 lo,hi=np.percentile(rep,[2.5,97.5]);se=rep.std(ddof=1)
 loo=[est(1-z) for z in np.eye(n)]
 print(tag,unit,obs,lo,hi,flush=True)
 return [tag,unit,x,ref,cover,y,len(w),w.row.nunique(),len(paths),n,obs,se,lo,hi,2*student.sf(abs(obs/se),n-1),min(loo),max(loo)]
rr=[]
for label in ['event','patient','path']:rr.append(estimate(g,label,'full'))
for tag,z in [('first',g[g['first']==1]),('common',g[g.wide]),('range',g[g.eligible]),('coverage',g[g.cover.between(.5,1.0001)&(g.cov0<=1.0001)&(g.cov1<=1.0001)])]:
 if z.pat.nunique()>35 and z["ne"].std()>0:rr.append(estimate(z,'event',tag))
for tag,x,y,ref,cov in [('top','top10','fold','start','cov0'),('end','endne','fold','end','cov1'),('mid','midne','fold','mid','covm'),('mid_total','ne','fold','mid','cov0'),('binary','ne','similar','start','cov0')]:
 rr.append(estimate(g,'event',tag,x,y,ref,cov))
o=pd.DataFrame(rr,columns='test unit x ref coverage y n pairs paths people beta bootse low high p_approx leaveMin leaveMax'.split());o['q']=bh(o.p_approx)
save(o,'B07_fixed')
