exec(open('core.py').read())
qcs=[k for k in qc if 'ASSAY_A' in k]
print('qc split',len(qcs),qc[:3]);print('clin',cl[:4])
pairs=[];tests=[]
for md,pref in [('POS','MP'),('NEG','MN')]:
 z=pd.read_pickle(md+'post.pkl')
 z0=pd.read_pickle(md+'pre.pkl')
 for label,mat in [('raw',nm),('QCpass',nm.loc[sv[sv<.3].index]),('rep',nm.loc[m[m.rep].index])]:
  x=mat[mat.index.str.startswith(pref)].values
  for f,q in [('linear',x),('log10',np.log10(x)),('log1p',np.log10(x+1)),('rank',pd.DataFrame(x).rank().values)]:
   c=np.corrcoef(q.T)
   delta=np.abs(c-z.values)
   tests.append([md,label,f,len(x),np.median(delta),delta.max()])
 for k,Q in [('pre',z0),('post',z)]:
  print(md,k,'qc',Q.loc[qc,qc].min().min(),Q.loc[qc,qc].median().median(),Q.loc[cl,cl].min().min())
out(pd.DataFrame(tests,columns='mode peaks transform n median_abs_err max_abs_err'.split()),'checkcorr')
print(pd.DataFrame(tests).sort_values(5).head(6))
