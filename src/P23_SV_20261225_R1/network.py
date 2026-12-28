exec(open('common.py').read())
u=table(J/'out_H14.tsv.gz');v0=table(J/'out_edges.tsv.gz')
print('edge_match',u.groupby('source').size().to_dict())
save(pd.concat([x.groupby(['layer','source','sign']).size().rename(k)for k,x in [('before',u),('final',v0)]],axis=1).reset_index(),'E11_edges')
w0=old('S42e')
print('edgevars',list(old('S42d'))[:28])
f=table('P23_Q6f_key.tsv')
print('qfields',list(f))
raw=table(J/'out_H15.tsv.gz')
raw['s1']=raw.edge1.map(u.set_index('edge').source);raw['s2']=raw.edge2.map(u.set_index('edge').source)
raw['keep']=raw.edge1.isin(v0.edge)&raw.edge2.isin(v0.edge)
rr=[]
for r in w0.itertuples():
 z=raw[(raw.layer==r.layer)&(((raw.s1==r.source1)&(raw.s2==r.source2))|((raw.s1==r.source2)&(raw.s2==r.source1)))]
 print(r.source1,r.source2,len(z),z.keep.sum(),z.both.value_counts(dropna=False).to_dict())
 rr.append([r.layer,r.source1,r.source2,r.all_pairs,r.both_estimable,r.both_retained,len(z),z.keep.sum(),sum(z.both==2),sum(z.keep&(z.both==2))])
save(pd.DataFrame(rr,columns='layer left right R16 R16_estim R16_pass original final original2 final2'.split()),'E12_scope')
print('c05',table('res/C05_overlap.tsv').query('test=="common_bc"').iloc[:1].to_dict('records'))
print('correction',[(k,v)for k,v in table('res/E10_S37e.tsv').iloc[-1].items()])
print('s37g',pd.merge(old("S37g"),old('S37d'),on=['person','episode','gap','f','A','B']).shape)
q=old('S37d')
for label,s in [('five',q[q.ab]),('global',q),('pair',q[q.A.isin([AA,CC])&q.B.isin([AA,CC])])]:
 v1=s[s.A==AA];v2=s[s.A==CC]
 print(label,len(s),v1.person.nunique(),v2.person.nunique(),len(set(v1.episode)&set(v2.episode)),s[s.A==AA].query('B==@CC').person.nunique())
print('QCK',table('res/E_QC_representatives_log.tsv').query('id in ["MP8544","MP3461","MN9894","MP7226","MP11509","MN12688"]')[['id','max_abs_diff','observed_count']].to_dict('records'))
