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

exec(part('assoc',102,144).split('def work')[0])
def one(col):
 return runone((col,mode,mat[col],y0,o0,ids,True,grp))
def scan(label,X0,Y0,O0,modes=['first','within'],group='',mask=None):
 global mode,mat,y0,o0,ids,grp
 grp=group
 ix=Y0.dropna().index.intersection(X0.index)
 mat=X0.loc[ix];y0=Y0.loc[ix];o0=O0.loc[ix];ids=ix.tolist()
 names=mat.columns[mat.notna().sum()>=20]
 print(label,len(ix),len(names),y0.shape,flush=True)
 for mode in modes:
  nm=label+'_'+mode
  if Path(nm+'.npz').exists():continue
  out=[]
  with Pool(nc) as p:
   for row in p.imap(one,names,chunksize=12):
    if row is not None:out.append(row)
  if not out:print('EMPTY',nm);continue
  nms,n,g,w,est,avg,real,valid=map(np.asarray,zip(*out));del out
  if mask is not None:valid&=mask.loc[nms,y0.columns].to_numpy()
  q=np.full(valid.shape,np.nan);q[valid]=bh(est[:,:,5][valid])
  qm=np.full(valid.shape,np.nan)
  if mode=='within':qm[valid]=bh(avg[:,:,5][valid])
  np.savez(nm+'.npz',names=nms.astype(str),y=y0.columns.values.astype(str),n=n,g=g,var=w,est=est,means=avg if mode=='within' else [],real=real.astype('int16'),valid=valid,q=q,qm=qm)
  print(nm,len(n),valid.sum(),np.isfinite(q).sum(),(q<=.05).sum(),np.nanmin(q),flush=True)
  del est,avg,valid,q,qm

scan('E04',log(F),V,O)
scan('E04det',(F>0).astype(float).where(F.notna()),V,O,group='det')
scan('E04pos',log(F.where(F>0)),V,O)
idx=pp.index[pp.primary];prot=px.loc[idx].T;obsP=po.loc[idx].T
tt=first(A.loc[V.index.intersection(prot.index)])
sc=V.loc[tt.index].quantile(.75)-V.loc[tt.index].quantile(.25)
good=sc[(sc>0)&(O.loc[tt.index].mean()>=.5)].index
gz(sc.rename('IQR').rename_axis('id').reset_index(),'H12scale')
both=O.loc[tt.index,good].T@obsP.loc[tt.index].astype(float)
np.savez('Hsupport.npz',x=good.values.astype(str),y=idx.values.astype(str),n=len(tt),dual=both.values,xr=O.loc[tt.index,good].sum().values,yr=obsP.loc[tt.index].sum().values)
scan('H12',V[good]/sc[good],prot,obsP,['first'])
scan('E03',log(S),V,O)
print('END assoc')
