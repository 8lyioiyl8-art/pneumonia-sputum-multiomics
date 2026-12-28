exec(open('common.py').read())
def read(k):return table(E/('out_'+k+'.tsv.gz'))
def rd(k):return read(k)
def gz(df,n):
 f=read(n)
 assert len(f)==len(df)
 rr=[]
 for k in ['beta','se','df','lo','hi','p','q','n','people','cv_gain','partialR2','deltaR2']:
  if k not in df or k not in f:continue
  x=df[k].to_numpy(float);y=f[k].to_numpy(float)
  rr.append([n,k,len(x),np.isfinite(x).sum(),np.isclose(x,y,rtol=1e-6,atol=1e-9,equal_nan=True).sum(),np.nanmax(abs(x-y))])
 save(pd.DataFrame(rr,columns='source variable rows finite agree maxerr'.split()),'E04_'+n)
 print('rerun',n,rr[:1])
for name,start,stop in [('overall','r=[]\ndef test','ref=table'),('audit','checks=[]',"print(w[['family'"),('path','m=adj.join','# Equal weight')]:
 py=(E/('P23_S8_'+name+'_R1.py')).read_text()
 u=py[py.index(start):py.index(stop)].replace("def rd(k):return table('out_'+k+'.tsv.gz')","def rd(k):return read(k)")
 exec(u)
