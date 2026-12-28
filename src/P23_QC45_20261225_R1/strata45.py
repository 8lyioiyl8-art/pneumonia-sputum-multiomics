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
t=l[l.row.isin(adj.index)].copy();t['adm']=t.row.map(d.adm)
t=t[t.duplicated(['adm','f'],keep=False)]
u=adj.copy();u['tv']=t.groupby('row').tv.mean().reindex(u.index)
r=[]
vv=diff(u)
vv['batch2']=(bb.loc[vv.i].to_numpy()==2).astype(int)
for md in ['POS','NEG']:
 for x1 in ['bc','fc','tv']:
  sel=vv if x1!='tv' else vv.dropna(subset='bc fc tv POS NEG rich miss intensity day age sex seq hx prior nnew nunc'.split())
  co='day age sex seq'+(' bc fc' if x1=='tv' else '')
  for k in [1,2]:
   tt=sel[sel.batch2==k-1]
   r.append(model(tt,x1,md,co,'batch',str(k)))
  tt=sel.copy()
  tt['inter']=tt.batch2*tt[x1]
  r.append(model(tt,'inter',md,co+' batch2 '+x1,'interaction',x1))
rr=pd.DataFrame(r);rr['q_batch']=bh(rr.p)
rr.to_csv('results/batch.tsv',sep='\t',index=False,float_format='%.12g')
print(rr[['test','x','y','n','people','beta','lo','hi','p']].round(4).to_string(index=False))
