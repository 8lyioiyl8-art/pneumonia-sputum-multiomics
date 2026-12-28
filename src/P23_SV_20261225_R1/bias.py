exec(open('common.py').read())
exec('data=[]'+code.split('data=[]')[1].split('res=[]')[0])
def remain(i,j):
 kill=set([N[rank[i]],N[rank[j]]])
 vals=[]
 for k in (i,j):
  vals.append(norm({j0:w for j0,w in tax[k].items() if N[j0] not in kill and w>0}))
 return tv0(*vals) if all(vals) else np.nan
b['bcRest']=[remain(i,j)for i,j in zip(b.i,b.j)]
g=l[l.row.isin(b.index)].copy();g['pat']=g.row.map(b.pat)
g['signed']=g.actual-g.expected;g['abs']=abs(g.signed)
g['coverClass']=np.select([g.cover<.5,g.cover<=1.0001],['low','regular'],'excess')
g['minRemain']=[min(sum(x>0 and k not in {N[rank[i]],N[rank[j]]} for k,x in ss[f,h][0].items()) for h in (i,j)) for f,i,j in zip(g.f,g.row.map(d.i),g.row.map(d.j))]
rr=[]
for name,w in [('total',g),*g.groupby('coverClass')]:
 sub=w.dropna(subset=['actual'])
 for unit,x in [('event',sub),('pair',sub.groupby(['pat','row']).mean(numeric_only=True).reset_index()),('patient',sub.groupby('pat').mean(numeric_only=True).reset_index())]:
  for col in ['signed','abs']:
   rr.append([name,unit,col,len(w),len(sub),sub.row.nunique(),int((w.minRemain==0).sum()),int((w.minRemain==1).sum()),x.actual.mean(),x.expected.mean(),*ci(x[col].values,x.pat.values)])
save(pd.DataFrame(rr,columns='cover unit stat eligible mapped pairs zero one actual expected'.split()+cc),'B01_bias')
m=g[g.coverClass!='excess'].groupby(['pat','coverClass'])[['abs','signed']].mean().unstack()
rr=[]
for k in ['abs','signed']:
 x=m[k].dropna()
 if {'low','regular'}<=set(x):rr.append([k,*ci((x.low-x.regular).values,x.index.to_numpy())])
save(pd.DataFrame(rr,columns=['low_minus_regular']+cc),'B02_cover')
rr=[]
b['complex']=g[g.minRemain>=2].groupby('row').without.mean()
for tag,z in [('available',b),('matched',b.dropna(subset=['without','tv','bcRest','bc'])),('multiple',b.dropna(subset=['complex','bcRest']))]:
 for x,y in [('bc','tv'),('bc','without'),('bcRest','without'),('bcRest','complex'),('expected','actual')]:
  rr.append(model(z,x,y,base,'retained',tag,extra=True))
reg(rr,'B03_removed')
b['absBias']=g.groupby('row')['abs'].mean();b['patient']=b.pat.map(pid);b['episode']=b.adm.map(eid)
save(b['patient episode gap bc bcRest tv without complex actual expected absBias withoutn actualn'.split()],'B04_pairs')
print('mapped ok')
