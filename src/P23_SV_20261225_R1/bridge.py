exec(open('common.py').read())
t=pd.read_pickle('events_private.pkl')
k0=pd.DataFrame(L['cov']).T.loc[U].recorded_batch
t['batch1']=t.i.map(k0);t['batch2']=t.j.map(k0)
t['pairbatch']=t.batch1+'—'+t.batch2
f=t[t.focus].copy()
print('concentration',f.groupby('pairbatch').agg({'f':['size','nunique'],'patient':'nunique','reverse_here':'sum'}))
stays=A.groupby('adm').apply(lambda x:'-'.join(k0.loc[x.sort_values('rnd').index].unique())).rename('batch')
print('batches',stays.value_counts().to_dict())
r=table('res/D11_raw.tsv').set_index('stay')
f['clinical_sputum']=f.episode.map(r.sputum_signal)
f['clinical_any']=f.episode.map(r.any_signal)
save(f.drop(columns='adm pat i j row'.split()),'A09_focus')
m=f[f.reverse_here].copy()
k=['patient','episode','f'];m0=m[m.gap.astype(str)=='12'].merge(m[m.gap.astype(str)=='23'],on=k,suffixes=('_12','_23'),validate='1:1')
assert (m0.B_12==m0.A_23).all() and len(m0)*2==len(m)
for x in ['joint','mag','all4','strict','clear','covered']:m0[x]=m0[x+'_12']&m0[x+'_23']
save(m0.drop(columns=[c for c in m0 if c.split('_')[0] in 'adm pat i j row'.split()]),'A10_roundtrip')
out=[]
for (p,w),x in f.groupby(['patient','episode']):
 out.append([p,w,stays.loc[x.adm.iloc[0]],x['first'].iloc[0],x.clinical_sputum.iloc[0],x.clinical_any.iloc[0],len(x),x.f.nunique(),x.A.eq(AA).sum(),x.A.eq(CC).sum(),x.reverse_here.sum()//2,x.joint.sum(),x.mag.sum(),x.all4.sum()])
print(save(pd.DataFrame(out,columns='patient stay batch first sputum any n paths ABtoCS CStoAB returns joint mag all4'.split()),'A11_people').iloc[:,4:].sum().to_dict())
rr=[]
for tag,g in [('focus',f),('any',t),('others',t[~t.focus])]:
 for lab,z in [('base',g),('joint',g[g.joint]),('mag',g[g.mag]),('all4',g[g.all4])]+list(g.groupby('pairbatch')):
  bid=set();diffp=set();repeat=set()
  for (pa,s0,s1),a0 in z.groupby(['f','A','B']):
   b0=z[(z.f==pa)&(z.A==s1)&(z.B==s0)]
   if len(b0):
    bid.add(pa)
    if len(set(a0.pat)|set(b0.pat))>1:diffp.add(pa)
    if a0.pat.nunique()>=2 and b0.pat.nunique()>=2:repeat.add(pa)
  rr.append([tag,lab,len(z),z.pat.nunique(),z.f.nunique(),len(bid),len(diffp),len(repeat)])
print(save(pd.DataFrame(rr,columns='scope subset n people paths bidir different_people both_ge2'.split()),'A12_direction').head(6))
j0=old('S37j')
q=table('P23_Q_values.tsv');q=q[q.iloc[:,0]=='4c']
print('j0',j0.shape,j0.head(1).to_dict('records'),q.shape,q.iloc[:,3].unique())
print('e0',old('S37e').tail(1).to_dict('records'))
print('histfirst',h.keys(),pd.Series(h['main']['count']).reindex(list(firstids)).value_counts(dropna=False).to_dict())
print('h12',[(k,v.shape) for k,v in np.load(J/'H12_first.npz',allow_pickle=True).items()])
