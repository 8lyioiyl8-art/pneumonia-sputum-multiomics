from pathlib import Path
import sys
sys.modules['numexpr']=sys.modules['bottleneck']=None
E=Path('../P23_S8_20261223_R1')
exec((E/'P23_S8_matched_R1.py').read_text().split('data=[]')[0].replace("Path('freeze.json')","(E/'freeze.json')").replace("loadp('private_","loadp(E/'private_"))
ids=table(B/'POSM01.tsv').dropna(subset=['i']).set_index('i').sort_index()
assert np.array_equal(ids.index,v.index)
bb=ids.batch
r1=table('../P23_SV_20261225_R1/res/E17_C03.tsv')
ss=pd.read_csv('results/peaks.tsv',sep='\t').set_index('ID')
q=table('results/allcheck.tsv').set_index('ID')
assert list(q.index)==list(table(J/'out_M08.tsv.gz').id)
mat=pd.DataFrame(np.load('early.npy'),index=q.index,columns=table(MD/'meta.data_pos_norm.tsv').columns[1:])
out=[]
for z in r1.itertuples():
 a1,a2=['R'+s for s in str(z.contrast)]
 tab=ids.reset_index().pivot(index='adm',columns='rnd',values='i')[[a1,a2]].dropna()
 i,j=tab[a1],tab[a2]
 def com(sr):return sr.loc[j].values-sr.loc[i].values
 rr=mat.loc[z.id,ids.name].set_axis(ids.index)
 mask=rr.gt(0).loc[i].values & rr.gt(0).loc[j].values
 t=ids.loc[i,['pat','batch']].reset_index(drop=True)
 t['pre']=com(np.log10(rr.where(rr>0)))
 t['post']=com(v[z.id])
 t['shift']=t.post-t.pre
 assert mask.sum()==t['shift'].notna().sum()
 tt=t.loc[mask]
 for typ in ['pre','post','shift']:
  aa=tt[typ].values
  b=fit(np.ones((len(aa),1)),aa[:,None],tt.pat.values,pos=0)[0]
  out.append([z.id,z.contrast,typ,len(aa),tt.pat.nunique(),*b,np.median(aa),np.median(abs(aa)),np.quantile(abs(aa),.9),np.mean(abs(aa))])
res=pd.DataFrame(out,columns='ID contrast type stays people beta se df lo hi p median medianabs p90abs meanabs'.split())
res['q28']=res.groupby('type').p.transform(bh)
res.to_csv('results/shift.tsv',sep='\t',index=False,float_format='%.12g')
w=res[res.type=='shift']
print('STAGE',w.beta.abs().max(),sum(w.q28<.05),w.medianabs.median(),w.p90abs.max())
print(w.reindex(w.beta.abs().sort_values(ascending=False).index).head(10).round(5).to_string(index=False))
print('clip',res.groupby('type').apply(lambda x:sum(x.q28<.05)))
