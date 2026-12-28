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
  for what in ['rep']:
   cols=a[a.rep&(a['mode']==mode)].index
   if what=='strict': cols=cols[ss.loc[cols].strict]
   if what=='minus60':cols=cols[ss.loc[cols].nQC2>0]
   V=z0[cols];dat=V.apply(lambda w:(w-w.mean())/w.std())
   dd=u.copy();dd[mode]=[np.sqrt(np.mean((ii-jj)**2)) for ii,jj in zip(dat.loc[u.i].to_numpy(),dat.loc[u.j].to_numpy())]
   if tag=='C' and what=='rep':print('check distance',mode,max(abs(dd[mode]-u[mode])))
   vv=diff(dd)

   for x1 in ['bc','fc','tv']:
    p=model(vv,x1,mode,'day age sex seq hx prior nnew nunc','S04_medical',tag)
    p['same']=int((vv[x1]*vv[mode]>0).sum())
    r.append(p)
t=pd.DataFrame(r);t['q']=t.groupby('test').p.transform(bh)
t.to_csv('results/medical.tsv',index=False,sep='\t')
print(t[['test','x','y','n','people','beta','lo','hi','q','same']].round(6).to_string(index=False))
def get(k):return table('results/'+k+'.tsv')
e=get('clinical_family')
for tag,g in e.groupby('task'):
 print(tag,len(g),pd.crosstab(g.qB<=.05,g.adjusted_q<=.05))
p=get('comparisons')
print('dir',p.direction.value_counts(),p.shape,'q28',sum(p.q28<.05),sum(p.qrepB<.05))
z=get('features');print('extra',z.loc[(z.upQC2>0)&(z.C2uniq==1)&z.rep,['ID','upQC2']])
print(z.loc[z.ID.isin(['MP11126','MP10247','MN9894','MN17585','MP11346','MP13311']),['ID','upQC1','upQC2','upClin1','upClin2','B1rank','C1rank','C1RSD','C2RSD','strict']].to_string(index=False))
rt=get('relations');print(rt[(rt.key=='H12_first')&(rt.qC<.05)].groupby('x').agg({'qC':'size','q':lambda s:sum(s<.05)}))
z0=get('triples');print(z0[~z0.after][['species','id','f']].drop_duplicates())
f=get('network')
assert f.shape[0]==135 and f.B1.notna().all() and f.B2.notna().all()
print(f.groupby('代谢峰').agg({'same_sample':['min','max'],'all_observed':['min','max'],'flip1':'sum','flip2':'sum'}))
m=get('overall');print('match',max(abs(m[(m.stage=='C')&(m['mask']=='rep')].eval('beta-orig',engine='python'))))
idx=table(J/'out_M08.tsv.gz').id
up=pd.DataFrame(np.load('../P23_QC45_20261225_R1/early.npy'),index=idx,columns=table(MD/'meta.data_pos_norm.tsv').columns[1:])
mis=sum(int((up.loc[k,ids.name].gt(0).values!=ob[k].values).sum())for k in idx);print('mask mismatch',mis)
print('paired samples',len(ids),ids.adm.nunique(),ids.pat.nunique())
print('end')
