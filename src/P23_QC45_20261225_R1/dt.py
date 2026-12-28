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
for mode in ('POS','NEG'):
 cols=a[a.rep&(a['mode']==mode)].index
 V=v.loc[:,cols]
 z=(V-V.mean())/V.std()
 bcent=(V-V.groupby(bb).transform('mean'))/V.groupby(bb).transform('std')
 for tag,dat in [('original',z),('control20',z.loc[:,ss.loc[cols].qc<=.20]),('ratiolimit',z.loc[:,ss.loc[cols].QCratio_post.between(.90,1.10)]),('remove22',z.drop(columns=cols.intersection(r1.id))),('scale_batch',bcent),('full_observed',z.loc[:,ob[cols].min()>0]),('before_common',None),('after_common',None),('batch_adjust',z)]:
  if dat is None:
   if not Path("upstream.pkl").exists():continue
   up=pd.DataFrame(np.load('early.npy'),index=table(J/'out_M08.tsv.gz').id,columns=table(MD/'meta.data_pos_norm.tsv').columns[1:])
   sub=up.loc[cols,ids.name].T.set_axis(v.index)
   sub=sub.loc[:,sub.gt(0).all(axis=0)&ob[cols].gt(0).all(axis=0)]
   if sub.shape[1]<5:continue
   w=np.log10(sub) if tag=='before_common' else V[sub.columns]
   dat=(w-w.mean())/w.std()
  dd=u.copy()
  dd[mode]=np.sqrt(np.mean((dat.loc[u.i].to_numpy()-dat.loc[u.j].to_numpy())**2,axis=1))
  if tag=='original':
   print('distance',mode,np.abs(dd[mode]-u[mode]).max())
   assert np.allclose(dd[mode],u[mode],atol=1e-8)
  vv=diff(dd)
  vv['batch2']=(bb.loc[vv.i].to_numpy()==2).astype(int)
  for x1 in ['bc','fc','tv']:
   sel=vv if x1!='tv' else vv.dropna(subset='bc fc tv POS NEG rich miss intensity day age sex seq hx prior nnew nunc'.split())
   co='day age sex seq'+(' bc fc' if x1=='tv' else '')+(' batch2' if tag=='batch_adjust' else '')
   p=model(sel,x1,mode,co,'delta',tag,str(dat.shape[1]))
   r.append(p)
rr=pd.DataFrame(r);rr['q_sensitivity']=rr.groupby('x').p.transform(bh)
rr.to_csv('results/delta.tsv',sep='\t',index=False,float_format='%.12g')
print(rr.pivot_table(index=['test','x'],columns='y',values='beta').round(4))
