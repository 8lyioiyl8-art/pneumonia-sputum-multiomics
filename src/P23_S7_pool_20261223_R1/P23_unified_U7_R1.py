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

base=A.copy()
def gaps(nm,x):
 global A
 for gap,i,j in spans(base.loc[x.index].rename_axis('i')):
  if len(j)<20:print('insufficient',nm,gap,len(j));continue
  A=base.copy()
  for c in ['seq','day0']:A.loc[j,c]=delta(base[c],i,j)
  scan(nm+gap,delta(x,i,j),delta(V,i,j),O.loc[i].set_axis(j)*O.loc[j],['delta'])
  A=base
for lab,x in [('S',pd.DataFrame({'Shannon':pd.Series(sh)})),('F',Y),('X',X)]:
 t=site(x);t=t.loc[t.index.intersection(A.index)];s=x.reindex(t.index)
 if lab!='S':t=log(t);s=log(s)
 dd=t-s;dd=dd.loc[dd.index.intersection(A.index[A.off==0])]
 scan('U07'+lab,dd,V,O)
 gaps('U07d'+lab,dd)
 for side,val in [('th',t),('sp',s)]:
  scan('U07'+side+lab,val.reindex(dd.index).where(dd.notna()),V,O)
print('END EB')

print('END U07')
