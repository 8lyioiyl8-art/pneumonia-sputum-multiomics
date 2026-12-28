exec(open("common.py").read())
out=[]
def bl(d,label,qs='q',target=0):
 y=d[qs]; x=d.p
 valid=x.notna()
 p=x[valid]
 if not len(p):return
 q0=p.rank(method='max')
 q=(p*len(p)/q0).sort_index() if False else (p*len(p)/q0).loc[p.sort_values().index][::-1].cummin()[::-1].clip(upper=1)
 for typ,count in [('finite',len(p)),('rows',len(d)),('planned',target)]:
  if not count:continue
  a=(q*count/len(p)).clip(upper=1)
  out.append([label,qs,len(d),len(p),int(y.notna().sum()),int((y<.05).sum()),typ,count,int((a<.05).sum()),(a-y).abs().max(),np.allclose(y[valid],a.reindex(p.index),atol=2e-7,rtol=1e-6)])
h=table(Path('../P23_S7_20261223_R1')/'out_B06_C05.tsv.gz')
for k,u in h.groupby('source'):
 print('M8source',k,len(u),u.family_size.unique()[:5])
 bl(u,k,'q',int(u.family_size.iloc[0]) if np.isfinite(u.family_size.iloc[0]) else 0)
g=table(J/'out_C03.tsv.gz')
for k,u in g[g.rep==True].groupby(['set','observed']):bl(u,'C03_'+str(k),'qrep',len(u))
o=save(pd.DataFrame(out,columns='source field n finite recorded_q hits correction denominator hits_recalculated maxerror match'.split()),'F01_M8')
print(o[o.correction=='planned'].to_string(index=False))
z=table(J/'out_tripleReview.tsv.gz')
print(z.groupby(['mode','pair','subset']).size())
out=[]
for k,u in z.groupby(['mode','pair','subset']):
 v=u[u.p.notna()].drop_duplicates('setid').copy()
 bl(v,str(k),'q_local',len(v))
y=save(pd.DataFrame(out,columns='source field n finite recorded_q hits correction denominator hits_recalculated maxerror match'.split()),'F02_S27')
print(y[y.correction=='planned'].to_string(index=False))
print(z.groupby(['mode','pair','subset']).setid.nunique())
