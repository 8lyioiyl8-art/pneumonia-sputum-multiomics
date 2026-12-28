from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open("pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

assert sha(Path('pool.pkl'))=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
exec(part('assoc',77,101))
def readB(s):return table(B/s)
K=a.index[a.rep];V=v[K];O=ob[K].astype(float)
h,co,firstids=pickle.load(open(B/'fxh2_private.pkl','rb'))
d,drug,h0=pickle.load(open(B/'expos0.pkl','rb'))
adm,fr,cm,labs,er,ab,cult=pickle.load(open(B/'clin.pkl','rb'))
pair,px,po,pi=pickle.load(open(B/'unifiedP.pkl','rb'))
_,pp=pickle.load(open(B/'gate.pkl','rb'))
A['hx']=A.adm.map(h['main']['count']);A['med']=drug.sum(1,min_count=1);A['curb']=A.adm.map(pd.to_numeric(adm.set_index('admission_id').baseline_curb65_recorded,errors='coerce'))
A['psrc']=A.index.to_series().map(pair.set_index('i').src.astype(str).eq('91003').astype(int))
def repeated(t):return t[t.adm.duplicated(False)]
def mdesign(cols):
 z=np.column_stack(cols).astype(float);return z[:,np.r_[True,True,np.ptp(z[:,2:],axis=0)>1e-10]]
def fdr(tab,groups):
 tab['q']=tab.groupby(groups,dropna=False).p.transform(bh);return tab

def read(s):return pd.read_csv('out_'+s+'.tsv.gz',sep='\t',dtype={'x':str,'y':str})
q=read('allhits');q=q[(q['sub']=='main')&q.family.isin(['E03','E04','E04det','E04pos','E07X','E07F','H12'])].copy()
lab=read('H09');lab=lab[(lab['mode']=='first')&(lab.q<=.05)].copy()
lab['key']=range(10000000,10000000+len(lab));lab['x']=lab.id;lab['y']=lab.lab;lab['family']='H09';lab['metabolite']=lab.id.map(a.Name)
q=pd.concat([q,lab[q.columns.intersection(lab.columns)]],ignore_index=True)
sc=read('H12scale').set_index('id').IQR
covs=['age','sex','day0','seq','hx','med','psrc']
def fast(z,x,y,w=False,adj='',loo=False):
 n=len(x);g=z.pat.to_numpy();G=len(set(g));bad=np.full((y.shape[1],6),np.nan)
 if G<20:return bad
 terms=[np.ones(n),x]
 if w:
  v0=pd.Series(x,index=z.index).groupby(z.adm).transform('mean').to_numpy()
  if len(set(g[abs(x-v0)>1e-10]))<10:return bad
  terms[1]=x-v0
  terms+=[v0,z.rnd=='R2',z.rnd=='R3']
 if adj!='none':terms+=[z.age,z.sex,z.off if w else z.day0,z.seq]
 for c in adj.split():
  if c in covs:terms.append(z[c])
 d0=mdesign(terms)
 if not np.isfinite(d0).all() or G<5*(d0.shape[1]-1) or np.linalg.matrix_rank(d0)<d0.shape[1]:return bad
 if not loo:
  f=fit(d0,y,g,hc=not w)
  return bad if f is None else f
 W=np.linalg.pinv(d0);beta=W@y;err=y-d0@beta
 if not w:
  lev=1-(W.T*d0).sum(1);est=beta[1]-np.divide(W[1],lev,out=np.full(n,np.nan),where=lev>1e-8)[:,None]*err
 else:
  est=[]
  for i in np.unique(g):
   mat=d0[g!=i]
   est.append(np.linalg.lstsq(mat,y[g!=i],rcond=None)[0][1] if np.linalg.matrix_rank(mat)==mat.shape[1] else np.full(y.shape[1],np.nan))
  est=np.array(est)
 return np.column_stack([beta[1],np.nanmin(est,axis=0),np.nanmax(est,axis=0),np.isfinite(est).sum(0),np.sum(est*beta[1]<0,axis=0),np.min(1-(W.T*d0).sum(1))*np.ones(y.shape[1])])
def frame(f,x,md,ys):
 if f=='H12':
  t=V[x]/sc[x];y=px.loc[ys].T;mask=po.loc[ys].T.astype(float).mul(O[x],axis=0)
 elif f=='H09':
  t=V[x]/float(lab.loc[lab.id==x,'iqr'].iloc[0]);y=labs[ys];mask=y.mul(0).add(1).mul(O[x],axis=0)
 else:
  y=V[ys];mask=O[ys]
  if f.startswith('E07'):
   u=X if f=='E07X' else Y;t=log(site(u[[x]])[x])-log(u[x])
  elif f=='E03':t=log(S[x])
  elif f=='E04det':t=(F[x]>0).astype(float).where(F[x].notna())
  elif f=='E04pos':t=log(F[x].where(F[x]>0))
  else:t=log(F[x])
 z=A.assign(x=t).dropna(subset=['x']);z=z.loc[z.index.intersection(y.dropna().index)]
 z=first(z) if md=='first' else repeated(z)
 return z,y.loc[z.index].values,mask.loc[z.index].values>0
def job(arg):
 (f,x,md),d0=arg;ys=list(d0.y)
 z,y,m=frame(f,x,md,ys);w=md=='within'
 rho=fast(z,z.x.to_numpy(),y,w,loo=True)
 assert np.allclose(rho[:,0],d0.beta.values,rtol=1e-5,atol=1e-8),(f,x,md,len(z),rho[0],d0.beta.iloc[0])
 u=d0.copy()
 for i,c in enumerate('ref loo_low loo_high loo_valid flips min_1h'.split()):u[c]=rho[:,i]
 u['dual_n']=m.sum(0);u['dual_rate']=m.mean(0)
 u['detected']=int((F.loc[z.index,x]>0).sum()) if f in ('E04','E04det','E04pos') else len(z)
 for name,adj in [('unadjusted','none'),('common',''),('hx','hx'),('drug','med'),('both','hx med'),('prot','psrc')]:
  if name=='prot' and f!='H12':continue
  b=z.hx.notna().values if name in ('common','hx','both') else np.ones(len(z),bool)
  t=z[b];i=t.index
  if w:i=repeated(t).index
  r=fast(z.loc[i],z.loc[i,'x'].to_numpy(),y[z.index.isin(i)],w,adj)
  u[name]=r[:,0];u[name+'_n']=len(i);u[name+'_p']=r[:,5]
 out=[]
 for j in range(len(ys)):
  zn=z[m[:,j]]
  if w:zn=repeated(zn)
  sel=z.index.isin(zn.index)
  r=fast(zn,zn.x.to_numpy(),y[sel,j:j+1],w)[0]
  rr=fast(zn,zn.x.to_numpy(),y[sel,j:j+1],w,'hx med')[0] if zn.hx.notna().all() else None
  if rr is None:
   z2=zn.dropna(subset=['hx']);z2=repeated(z2) if w else z2
   rr=fast(z2,z2.x.to_numpy(),y[z.index.isin(z2.index),j:j+1],w,'hx med')[0]
  out.append([zn.pat.nunique(),*r,rr[0]])
 for j,c in enumerate('dual_patients dual_beta dual_se dual_df dual_lo dual_hi dual_p dual_adjusted'.split()):u[c]=np.array(out)[:,j]
 return u

done=[]
with Pool(nc)as pool:
 for i,t in enumerate(pool.imap_unordered(job,q.groupby(['family','x','mode']),chunksize=4)):
  done.append(t)
  if i%500==0:print(i,flush=True)
s=pd.concat(done).sort_values('key')
assert len(s)==len(q)
def reason(r):
 if r.family not in ['H12','H09','E03','E04']:return 'supporting comparison'
 if r.detected<10:return 'sparse'
 if r.loo_valid<r.patients or r.flips:return 'leave-one-out'
 if r.dual_rate<.5 or r.dual_patients<20:return 'measurement'
 for c in ['common','hx','drug','both','dual_beta','dual_adjusted']+(['prot'] if r.family=='H12' else []):
  if not np.isfinite(r[c]) or r[c]*r.beta<=0:return c
 return 'candidate'
s['status']=s.apply(reason,axis=1);gz(s,'H13')
print(s.groupby(['family','mode','status']).size().to_string());print('END H13')
