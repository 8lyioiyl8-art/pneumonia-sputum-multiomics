exec(open('common.py').read())
rr=[];data0=[];keys=[]
links=table(E/'out_mapping_237.tsv.gz')
for typ in ['E03','E04','E04pos']:
 for md in ['first','within']:
  z=np.load(J/f'{typ}_{md}.npz')
  m=z['q'];r,s=np.where(m<.05);rr.append([typ,md,m.size,int(z['valid'].sum()),np.isfinite(m).sum(),len(r),np.nanmin(m)])
  if md=='within' and typ in ['E03','E04']:keys+=list(zip([typ]*len(r),z['names'][r],z['y'][s]))
  if typ=='E04':
   tab=pd.DataFrame(m,index=z['names'],columns=z['y']);links[md+'Q']=[tab.at[f,k] if f in tab.index else np.nan for f,k in zip(links.f,links.id)]
save(pd.DataFrame(rr,columns='type mode grid eligible finite significant minq'.split()),'C06_screens')
print('keys',len(keys),keys[:5])
keys+=list(zip(['link']*len(links),links.f,links.id))
def calc(typ,key,k,scope,xx):
 obs=ob[k].eq(1)
 t=A.copy();t['y']=v[k].where(obs) if scope=='measured' else v[k]
 t['x']=xx;t['seen']=obs;t=t.dropna(subset=['x','y'])
 t=t[t.duplicated('adm',keep=False)]
 t=t[t.adm.isin(first(t).adm)].copy()
 t['avg']=t.groupby('adm').x.transform('mean')
 t['dev']=t.x-t.avg;t['r2']=(t.rnd=='R2').astype(float);t['r3']=(t.rnd=='R3').astype(float)
 nv=t[t.dev.abs()>1e-10].pat.nunique()
 struct=dict(family=typ,key=key,peak=k,scope=scope,pat_n=t.pat.nunique(),stays=t.adm.nunique(),samples=len(t),measured=int(t.seen.sum()),vary=nv,within_sd=t.dev.std(),between_sd=first(t).avg.std())
 for label,x,c in [('first','x','age sex day0 seq'),('mean','avg','dev age sex r2 r3 off seq'),('within','dev','avg age sex r2 r3 off seq'),('mean_minus_within','avg','x age sex r2 r3 off seq')]:
  r=model(first(t) if label=='first' else t,x,'y',c,typ,label,key,False) if nv>=10 else {'status':'vary<10'}
  data0.append(dict(**struct,estimand=label,**{k1:r.get(k1,np.nan) for k1 in ['status','beta','se','lo','hi','p','df']}))
for typ,key,k in keys:
 xx=log(S[key]) if typ=='E03' else log(F[key])
 for sc in ['measured','full']:calc(typ,key,k,sc,xx)
t=pd.DataFrame(data0)
t['q']=t.groupby(['family','scope','estimand']).p.transform(bh)
save(t,'C07_levels')
print('group',t[(t.estimand=='mean_minus_within')].groupby(['family','scope']).agg(n=('p','count'),hits=('q',lambda x:(x<.05).sum())).to_string())
paths=table(E/'out_paths_extended.tsv.gz');sel=paths[(paths.family=='added')&(paths.full_q<=.05)]
source=table(B/'rr_E01_links.tsv')
rx=source[source.tier=='exact'].copy();rx['id']=rx.ID.map(a.key).map(a.loc[a.rep].reset_index().set_index('key').iloc[:,0])
rx=rx.rename(columns={'pathway':'f'});rx=rx[['f','id','reaction','role','side','arrow','optional','metacyc_compound']].drop_duplicates()
w=links.merge(rx,on=['f','id'],how='left')
save(w,'C08_roles')
print('lipid',sel.feature.unique(),w[w.f.isin(sel.feature)][['f','id','role']].drop_duplicates().head(15).to_dict('records'))
print(t.query("family=='E03' and scope=='measured'")[['key','peak','pat_n','estimand','beta','lo','hi','q']].round(4).to_string(index=False))
print('n',links[links.q237<.05][['id','f']].to_dict('records'))
