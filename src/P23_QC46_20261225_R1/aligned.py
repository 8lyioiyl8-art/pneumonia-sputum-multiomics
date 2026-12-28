from pathlib import Path
import sys,os
assert os.getenv('SLURM_JOB_ID')
prev=Path('../P23_QC3_20261224_R1')
svdir=Path('../P23_SV_20261225_R1')
exec((prev/'P23_QC3_20261224_R1_check.py').read_text().split("print('shapes'")[0])
def out(x,name):
 pd.DataFrame(x).to_csv('results/'+name+'.tsv',index=False,sep='\t',float_format='%.12g',na_rep='NA')
Path('results').mkdir(exist_ok=True)

old=Path('../P23_QC45_20261225_R1')
ss=rd(old/'results/allcheck.tsv').set_index('ID')
assert list(ss.index)==list(nm.index)
uu=pd.DataFrame(np.load(old/'early.npy'),index=ss.index,columns=nm.columns)
def matrices(stage):
 with zipfile.ZipFile("matrix.zip") as z:
  dfs=[]
  for mo in ['pos','neg']:
   name,=[s for s in z.namelist() if s.endswith('/'+mo+'/normalized_by_'+stage+'.csv')]
   b=z.read(name)
   df=pd.read_csv(io.BytesIO(b),float_precision='round_trip',index_col=0)
   print(mo,stage,df.shape,nm.shape,df.columns.difference(nm.columns).tolist()[:3],nm.columns.difference(df.columns).tolist()[:3],sum(df.columns!=nm.columns),sum(df.index!=rd(N[['pos','neg'].index(mo)]).ID.values))
   assert df.columns.is_unique and df.index.is_unique and set(df.columns)==set(nm.columns)
   assert set(df.index)==set(rd(N[['pos','neg'].index(mo)]).ID)
   assert np.isfinite(df.values).all() and df.values.min()>0
   dfs.append(df)
 return pd.concat(dfs).loc[nm.index,nm.columns]
pre=matrices('none');post=matrices('SERRF')
def logv(z):return np.log10(z.loc[:,ids.name].T.set_axis(v.index))[v.columns]
preV=logv(pre);postV=logv(post)
print("check",np.max(abs(postV-v).values),np.max(abs(logv(nm)-v).values),sha(N[0]),sha(N[1]))
assert np.max(abs(logv(nm)-v).values)==0
preV.to_pickle('noneV.pkl');postV.to_pickle('afterV.pkl')

from decimal import Decimal
S=pd.DataFrame(list(openpyxl.load_workbook(files[2],read_only=True,data_only=True).active.values)[1:],columns=['inj','name','group','order','batch']).set_index('name')
print(S.shape,S.batch.value_counts(),S['order'].head(2))
qs=[qc[:14],qc[14:]];assert all('ASSAY_A' in k for k in qs[0])
T=ss[['mode','rep','fig2','fig6f','strict','focus']].copy()
vals=[];corr=[];checks=[];cv=[];hx=[]
for i,f0 in enumerate(N):
 mo=['POS','NEG'][i];I=ss.index[ss['mode']==mo]
 aa=rd(f0).set_index('ID')
 with zipfile.ZipFile("matrix.zip") as z:
  path,=[s for s in z.namelist() if s.endswith('/'+mo.lower()+'/normalized_by_SERRF.csv')]
  tx=pd.read_csv(io.BytesIO(z.read(path)),dtype=str,index_col=0)
 rx=pd.read_csv(f0,sep='\t',dtype=str,index_col=0)
 for name,cc in [('qc',qc),('clinical',cl)]:
  dd=(post.loc[I,cc]-nm.loc[I,cc]).abs();rel=dd/nm.loc[I,cc]
  d0=uu.loc[I,cc];d1=pre.loc[I,cc];x=abs(d1/d0.where(d0>0)-1)
  ne=sum(Decimal(s)!=Decimal(t) for s,t in zip(tx.loc[I,cc].values.flat,rx.loc[I,cc].values.flat) if s!=t)
  checks.append([mo,name,len(I),len(cc),dd.size,ne,(dd.values!=0).sum(),dd.values.max(),rel.values.max(),(rel.values>1e-10).sum(),(d0.values==0).sum(),d0.isna().sum().sum(),(d0.values<0).sum(),(d0.values>0).sum(),(x.values>1e-9).sum(),np.nanmax(x.values)])
 for step,X in [('none',pre),('SERRF',post)]:
  Z=X.loc[I,qc];r=Z.std(1)/Z.mean(1)
  for g,ix in [('all',I),('QC30',I[uu.loc[I,qc].gt(0).all(1)]),('rep',I[ss.loc[I].rep])]:
   h=r.loc[ix];cv.append([mo,step,g,len(ix),h.mean(),h.median(),h.median()*np.sqrt(29/30),h.mean()*np.sqrt(29/30),sum(h<=.3)])
  zz=pd.DataFrame(np.corrcoef(X.loc[I].values.T),index=nm.columns,columns=nm.columns)
  ref=pd.read_pickle(old/(mo+('pre' if step=='none' else 'post')+'.pkl'))
  ix1,ix2=[ids[ids.batch==k].name for k in [1,2]]
  block=lambda q:zz.loc[q,q].values[np.triu_indices(len(q),1)]
  corr.append([mo,step,zz.loc[qs[0],qs[1]].stack().median(),np.median(np.r_[block(ix1),block(ix2)]),zz.loc[ix1,ix2].stack().median(),abs(zz.loc[ref.index,ref.columns]-ref).max().max()])
for k,g in enumerate(qs,1):
 i=ids[ids.batch==k].name
 T['upQC'+str(k)]=uu[g].gt(0).sum(1);T['upClin'+str(k)]=uu[i].gt(0).sum(1)
 T['missQC'+str(k)]=uu[g].isna().sum(1)
 for stage,X in [('B',pre),('C',post)]:
  Z=X[g];s=stage+str(k)
  T[s+'uniq']=Z.nunique(axis=1);T[s+'min']=Z.min(1);T[s+'max']=Z.max(1);T[s+'RSD']=Z.std(1)/Z.mean(1)
  T[s+'clin']=X[i].median(1);T[s+'rho']=Z.rank(axis=1).corrwith(pd.Series(range(len(g)),index=g),axis=1)
  T[s+'rank']=Z.idxmin(1)
 T['ratio'+str(k)]=(post[i]/pre[i]).median(1)
 T['medAbsLog'+str(k)]=np.log10(post[i]/pre[i]).abs().median(1)
for records,cols,name in [(checks,'mode group peaks samples cells decimalDiff floatDiff maxAbs maxRel gt1e10 zero na neg positive posDiff1e9 maxRelAB','identity'),(cv,'mode stage group n mean median medianPop meanPop pass','RSD'),(corr,'mode stage crossQC withinClin betweenClin previousMaxDiff','similarity')]:
 w=pd.DataFrame(records,columns=cols.split());out(w,name);print(name,w.to_string(index=False))
T.index.name='ID'
out(T.reset_index(),'features')
Q=T[T.rep&(T.upQC2==0)]
out(Q.reset_index(),'QCzero')
for tag,lst in [('all',T),('rep',T[T.rep]),('zero',Q),('fig2',T[T.fig2]),('6f',T[T.fig6f])]:
 print(tag,len(lst),len(lst[lst.upQC2==0]),pd.crosstab(lst.B2uniq==1,lst.C2uniq==1),lst.strict.sum())
h='MP11126 MP12347 MP11346 MN14531 MN11580 MN17585 MN9894 MN11085 MN7761 MN6933 MP8544 MP3461 MN12688 MP11509 MP7226'.split()
print(T.loc[h,'upQC1 upQC2 upClin1 upClin2 B2uniq C2uniq B2min C2min B1RSD C1RSD B2RSD C2RSD B1clin B2clin C1clin C2clin'.split()].round(4).to_string())
out([[p,q,uu.at[p,q],pre.at[p,q],post.at[p,q]] for p in T.index[(T.upQC2==0)|T.index.isin(h)] for q in qc],'tempQC')
w=rd('results/tempQC.tsv');w.columns=['id','qc','upstream','none','SERRF'];out(w,'points')
print('order',ids.columns)
print('3excl',len(set(cl)-set(ids.name)))
with open('results/source.tsv','w') as f:
 for ff in [*N,files[2],J/'pool.pkl',J/'out_M08.tsv.gz',old/'early.npy',old/'results/allcheck.tsv',svdir/'res/E17_C03.tsv',old/'source.rar',*list((old/'input').rglob('MN6933.png'))]:
  print(sha(ff),ff.resolve(),sep='\t',file=f)
