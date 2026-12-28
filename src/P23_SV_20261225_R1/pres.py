exec(open('common.py').read())
rr=[]
for i,row in old("S37k").iterrows():
 t=l[l.row.isin(adj.index)&(l.fold<=np.log2(row.maximum_ratio))];n=t.row.unique()
 a0=[d.loc[n].pat.nunique(),len(n),len(t),t.lead.sum(),round(100*t.lead.mean(),3)]
 rr.append([row.maximum_ratio,*a0,np.allclose(a0,row.iloc[2:].values)])
print(save(pd.DataFrame(rr,columns='bound patients pairs valid changes percent match'.split()),'A13_bands'))
j0=old('S37j')
q=table('P23_Q_values.tsv');q=q[q.iloc[:,0]=='4c'];rr=[]
for g,qq in q.groupby(q.columns[2]):
 for ep,x in j0.groupby('episode'):
  err=[]
  for _,r in qq.iterrows():
   t,k=r.iloc[3].split();v0=x[x.R==int(t[1:])][k].iloc[0]*100
   err.append([g,ep,t,k,v0,float(r.iloc[5]),abs(v0-float(r.iloc[5]))])
  if max(a[-1] for a in err)<.00001:rr.extend(err)
print('fig4',len(rr));save(pd.DataFrame(rr,columns='panel S37episode time species expected printed absDiff'.split()),'A14_panel')
save(old('S42e'),'E09_combinations')
z=np.load(J/'H12_first.npz',allow_pickle=True);o=np.load(J/'obsH12.npz',allow_pickle=True)
assert list(z['names'])==list(o['x']) and list(z['y'])==list(o['y'])
rr=[]
for i,k in zip(*np.where((z['q']<.05)|(o['q']<.05))):
 rr.append([z['names'][i],z['y'][k],z['g'][i],*z['est'][i,k],z['q'][i,k],*o['n_beta_se_df_p'][i,k],o['q'][i,k]])
r=save(pd.DataFrame(rr,columns='peak protein G beta se df lo hi p q realN realBeta realSE realDF realP realQ'.split()),'D18_protein')
print('H12 join',len(r),sum((r.q<.05)&(r.realQ<.05)))
print('ZIPFP',zipfile.ZipFile(D/'P23_103_20261224_R1'/'Support.zip').namelist())
print('S31',zipfile.ZipFile(D/'P23_103_20261224_R1'/'Full.zip').open('S31/P05.tsv.gz').read(6))
print('history_17',table('res/D17_history.tsv').main.fillna(-1).clip(upper=2).value_counts().to_dict())
print('cols',list(l));print('Dsettings',list(A))
# Private project-file enumeration omitted.
