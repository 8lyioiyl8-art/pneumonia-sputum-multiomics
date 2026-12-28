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
 q=pd.read_csv('results/review.tsv',sep='\t').set_index('ID')
 assert list(table(J/'out_M08.tsv.gz').id)==list(pd.concat([table(MD/f'meta.data_{k}_norm.tsv') for k in ('pos','neg')]).ID)
 zero=ss.loc[cols].QCpost_2
 raw=pd.DataFrame(np.load('early.npy'),index=table(J/'out_M08.tsv.gz').id,columns=table(MD/'meta.data_pos_norm.tsv').columns[1:])
 have=raw.loc[cols]
 ok=(have[[f for f in have if f.startswith('QC') and 'ASSAY_A' in f]]>0).any(axis=1)&(have[[f for f in have if f.startswith('QC') and 'ASSAY_B' in f]]>0).any(axis=1)
 strict=ss.loc[cols].QCcomplete & (ss.loc[cols].qc<=.20) & ss.loc[cols].QCratio_post.between(.9,1.1) & (ss.loc[cols,['orderQC_1','orderQC_2']].abs().max(axis=1)<=.6)
 for tag,dat in [('bothQC',z.loc[:,ok]),('allQC',z.loc[:,ss.loc[cols].QCcomplete]),('strict',z.loc[:,strict]),('obs_up',None),('obs_final',None)]:
  dd=u.copy()
  if dat is None:
   obs=ob.loc[:,cols].gt(0)
   tmp=np.log10(have.loc[:,ids.name].T.set_axis(V.index).where(obs)) if tag=='obs_up' else V.where(obs)
   assert tmp.notna().sum().sum()==obs.sum().sum()
   dat=(tmp-tmp.mean())/tmp.std()
   qn=(dat.loc[u.i].notna().values&dat.loc[u.j].notna().values).sum(1)
   print(tag,mode,'min max',qn.min(),qn.max())
   assert qn.min()>0
  dd[mode]=np.sqrt(np.nanmean((dat.loc[u.i].to_numpy()-dat.loc[u.j].to_numpy())**2,axis=1))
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
rr.to_csv('results/strict.tsv',sep='\t',index=False,float_format='%.12g')
print(rr.pivot_table(index=['test','x'],columns='y',values='beta').round(4))
