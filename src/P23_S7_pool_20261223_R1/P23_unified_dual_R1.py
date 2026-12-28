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

z=np.load('Hsupport.npz');ids=z['x'];pids=z['y']
sc=table('out_H12scale.tsv.gz').set_index('id').IQR
tt=first(A.loc[V.index.intersection(px.columns)])
X0=(V.loc[tt.index,ids]/sc[ids]).to_numpy().T; Y0=px.loc[pids,tt.index].to_numpy()
mask=po.loc[pids,tt.index].to_numpy(bool)
assert np.isfinite(Y0).all()
real=O.loc[tt.index,ids].T.to_numpy(bool)
cov=np.column_stack([np.ones(len(tt)),tt.age,tt.sex,tt.day0,tt.seq]);cov=cov[:,np.r_[True,np.ptp(cov[:,1:],axis=0)>1e-10]]
def work(i):
 d=np.column_stack([X0[i],cov])
 out=[]
 for j in range(0,len(pids),192):
  e=slice(j,j+192);u=mask[e]&real[i];n=u.sum(1);df=n-d.shape[1]
  t=u[:,:,None]*d
  gram=np.swapaxes(t,1,2)@t
  q=np.linalg.pinv(gram,hermitian=True)@np.swapaxes(t,1,2)
  lev=1-np.einsum('ij,bji->bi',d,q)
  beta=np.einsum('bji,bi->bj',q,Y0[e]);er=Y0[e]-beta@d.T
  se=np.linalg.norm(q[:,0,:]*er/np.where(lev>1e-7,lev,np.nan),axis=1)
  ok=(n>=max(20,5*(d.shape[1]-1)))&(np.linalg.matrix_rank(gram)==d.shape[1])&(lev.min(axis=1)>1e-7)&(se>1e-10)
  c=beta[:,0];p=2*stdtr(df.astype(float),-abs(c/np.where(ok,se,np.nan)))
  out.append(np.column_stack([n,np.where(ok,c,np.nan),np.where(ok,se,np.nan),df,p]))
 return np.vstack(out)
with Pool(nc)as pool:t=np.stack(pool.map(work,range(len(ids)),chunksize=7))
assert np.all(t[:,:,0]==z['dual'])
qq=bh(t[:,:,4].ravel()).reshape(t.shape[:2])
np.savez_compressed('obsH12.npz',x=ids,y=pids,n_beta_se_df_p=t,q=qq)
h=table('out_H13.tsv.gz');l=h[h.family=='H12'].copy()
ii=pd.Index(ids).get_indexer(l.x);jj=pd.Index(pids).get_indexer(l.y)
l['restricted_q']=qq[ii,jj];l['refit']=t[ii,jj,1]
print('check',np.nanmax(abs(l.refit-l.dual_beta)),sum(l.restricted_q<=.05),np.isfinite(qq).sum())
assert np.nanmax(abs(l.refit-l.dual_beta))<1e-5
gz(l,'H12review');print('END H12')
