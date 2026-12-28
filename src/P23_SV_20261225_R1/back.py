exec(open('common.py').read())
k0=pd.DataFrame(L['cov']).T.loc[U].recorded_batch
bl=A.groupby('adm').apply(lambda x:k0.loc[x.index[0]])
assert k0.eq(A.adm.map(bl)).all()
bl.index=bl.index.map(eid)
tr=table('res/A01_triplets.tsv')
m=table('res/D11_raw.tsv').set_index('stay')
st=A.assign(batch=k0).groupby('pat').batch.nunique()
print("overlapbatch",sum(st>1))
rr=[];r2=[]
for lab,ix in list(bl.groupby(bl).groups.items())+[('sputum',m[m.sputum_signal].index),('any',m[m.any_signal].index),('all',bl.index)]:
 g=tr[tr.episode.isin(ix)];v0=g[g.self_control]
 zz=v0.lead1-v0.lead0
 rr.append([lab,len(ix),A[A.adm.map(eid).isin(ix)].pat.nunique(),len(g),*(g.group.eq(x).sum()for x in ['same','early','late','return','all']),len(v0),v0.lead0.mean(),v0.lead1.mean(),zz.mean(),sum(zz>0)])
 td=dd[dd.adm.map(eid).isin(ix)] if 'adm' in dd else dd[dd.index.map(eid).isin(ix)]
 for x in ['bc','fc','tv']:
  for y in ['POS','NEG']:
   r2.append(model(td,x,y,'day age sex seq','subset',lab,x,True))
print(save(pd.DataFrame(rr,columns='subset stays people triplets same early late return all self sameM changeM diff higher'.split()),'D15_subsets').to_string(index=False))
reg(r2,'D16_subsets')
print('dd',list(dd),dd.shape)
z=np.load(J/'H12_first.npz',allow_pickle=True);o=np.load(J/'obsH12.npz',allow_pickle=True)
print('h12 re',[(k,v.shape)for k,v in o.items()],np.sum(z['q']<.05),np.sum(o['q']<.05))
print('MP',str(z['names'][0])[:55],str(o['x'][0])[:55])
print('meta',list(pd.DataFrame(meta['detections']).iloc[0].raw_fields)[:24])
w=table(B/'history_per_admission_private.tsv')
ix=w[w.admission_id.isin(firstids)]
save(pd.DataFrame({'stay':ix.admission_id.map(eid),'source':ix.state,'old':ix['count'],'main':ix.admission_id.map(h['main']['count']),'strict':ix.admission_id.map(h['strict']['count']),'dx':ix.admission_id.map(h['dx']['count'])}),'D17_history')
print('firstdx',ix[ix.state.str.startswith('仅')].admission_id.map(h['main']['count']).to_list())
print('S37k',old('S37k').to_dict('records'))
print('S42e',old('S42e').columns.tolist())
