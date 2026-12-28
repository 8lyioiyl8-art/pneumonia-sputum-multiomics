from pathlib import Path
import sys
sys.modules['numexpr']=sys.modules['bottleneck']=None
E=Path('../P23_S8_20261223_R1')
exec((E/'P23_S8_matched_R1.py').read_text().split('data=[]')[0].replace("Path('freeze.json')","(E/'freeze.json')").replace("loadp('private_","loadp(E/'private_"))
ids=table(B/'POSM01.tsv').dropna(subset=['i']).set_index('i').sort_index()
assert np.array_equal(ids.index,v.index)
bb=ids.batch
r1=table('../P23_SV_20261225_R1/res/E17_C03.tsv')
ss=pd.read_csv('../P23_QC45_20261225_R1/results/allcheck.tsv',sep='\t').set_index('ID')
t=l[l.row.isin(adj.index)].copy();t['adm']=t.row.map(d.adm)
t=t[t.duplicated(['adm','f'],keep=False)]
u=adj.copy();u['tv']=t.groupby('row').tv.mean().reindex(u.index)
r=[]

print(ids.groupby(['batch','rnd']).order.agg(['size','min','max']))
ids.groupby(['batch','rnd']).order.agg(['size','min','max']).to_csv('results/order.tsv',sep='\t')
Q=table('../P23_SV_20261225_R1/res/C01_models.tsv')
for mode in ('POS','NEG'):
 for tag,file in [('B','noneV.pkl'),('C','afterV.pkl')]:
  z0=pd.read_pickle(file)
  for what in ['rep','strict','minus60']:
   cols=a[a.rep&(a['mode']==mode)].index
   if what=='strict': cols=cols[ss.loc[cols].strict]
   if what=='minus60':cols=cols[ss.loc[cols].nQC2>0]
   V=z0[cols];dat=V.apply(lambda w:(w-w.mean())/w.std())
   dd=u.copy();dd[mode]=[np.sqrt(np.mean((ii-jj)**2)) for ii,jj in zip(dat.loc[u.i].to_numpy(),dat.loc[u.j].to_numpy())]
   if tag=='C' and what=='rep':print('check distance',mode,max(abs(dd[mode]-u[mode])))
   vv=diff(dd)
   for x1,c in [('bc',''),('fc',''),('tv',''),('tv',' bc fc'),('tv',' bc fc common')]:
    sel=vv if 'common' not in c else vv.dropna(subset='bc fc tv POS NEG rich miss intensity day age sex seq hx prior nnew nunc'.split())
    co='day age sex seq'+c.replace(' common','')
    p=model(sel,x1,mode,co,'delta_shared','joint' if c else 'univ','common' if 'common' in c else 'all',True)
    rr=Q[(Q.family==p['family'])&(Q.x==x1)&(Q.y==mode)&(Q.test==p['test'])&(Q.feature==p['feature'])]
    p.update(stage=tag,mask=what,peaks=len(cols),orig=rr.beta.iloc[0]);r.append(p)
T=pd.DataFrame(r).drop(columns=['p']);T.to_csv('results/overall.tsv',sep='\t',index=False)
print(T[T['mask']=='rep'][['stage','x','y','test','feature','people','n','beta','lo','hi','deltaR2','cv_gain','orig']].round(5).to_string(index=False))
print(T[(T['mask']!='rep')&(T.test=='univ')][['stage','mask','peaks','x','y','beta']].round(4).to_string(index=False))
