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
z=table(J/'out_E05.tsv.gz')
for k,u in z[z.eligible].groupby(['mode','pair','subset']):
 v=u.drop_duplicates(['key','n','patients','beta','se']).copy()
 bl(v,str(k),'q_local',len(v))
y=save(pd.DataFrame(out,columns='source field n finite recorded_q hits correction denominator hits_recalculated maxerror match'.split()).query("correction=='planned'"),'F02_S27')
print(y.to_string(index=False))
r=[]
for (mo,sub),u in z[z.eligible].groupby(['mode','subset']):
 v=u.pivot(index=['x','f','id'],columns='pair',values='q_local').dropna()
 r.append([mo,sub,len(v),int((v<=.05).all(axis=1).sum())])
print(save(pd.DataFrame(r,columns=['mode','subset','eligible','all3']),'F03_triples'))
