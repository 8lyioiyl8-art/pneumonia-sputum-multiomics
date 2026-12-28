from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open("pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

exec(part('assoc',77,101))
oldres=table('out_E02.tsv.gz')
D=pickle.load(open('dist.pkl','rb'));bc=pickle.load(open(B/'bc.pkl','rb'))
tri=A.reset_index().pivot(index='adm',columns='rnd',values='i').dropna()
t=tri.values.T
print('scope',S.shape,F.shape,F.dropna().shape,flush=True)
pairs=[];res=[]
for mo in ('POS','NEG'):
 sel=a.index[a.rep&(a['mode']==mo)&(a.core==1)]
 print(mo,'fully observed',len(sel),flush=True)
 if not len(sel):continue
 assert ob[sel].min().min()==1
 zz=v[sel];zz=(zz-zz.mean())/zz.std()
 for label,x in [('species',S.fillna(0)),('function',F)]:
  for gap,i,j in spans(A):
   d=pd.DataFrame({'pat':A.loc[j,'pat'],'adm':A.loc[j,'adm'],'gap':gap,'mode':mo,'layer':label,'x':[braycurtis(h,l) if np.isfinite(h+l).all() else np.nan for h,l in zip(x.loc[i].values,x.loc[j].values)],'y':np.sqrt((delta(zz,i,j)**2).mean(axis=1)),'day':delta(A.day0,i,j),'seq':delta(A.seq,i,j),'age':A.loc[j,'age'],'sex':A.loc[j,'sex']})
   assert len(sel)>0
   if label=='species': assert np.allclose(d.x,bc['sputum',gap].reindex(j))
   pairs.append(d.dropna())
  p=pd.concat(pairs[-3:])
  g1=p[p.gap=='12'].set_index('adm');g2=p[p.gap=='23'].set_index('adm')
  index=g1.index.intersection(g2.index)
  e=g2.loc[index].copy()
  for c in ['x','y','day','seq']:e[c]=e[c]-g1.loc[index,c]
  for typ,d in [('pooled',p),('adjacent',p[p.gap!='13']),('same_admission_difference',e),('median_days',p[p.day==p.gap.map({'12':2,'13':6,'23':4})])]:
   cols=[np.ones(len(d)),d.x,d.day,d.age,d.sex,d.seq]
   if typ!='same_admission_difference':
    cols+=list(pd.get_dummies(d.gap,drop_first=True,dtype=float).values.T)
   Z=np.column_stack(cols);Z=Z[:,np.r_[True,np.ptp(Z[:,1:],axis=0)>0]]
   while np.linalg.matrix_rank(Z)<Z.shape[1] and typ=='median_days':Z=np.delete(Z,2,axis=1)
   row=fit(Z,d[['y']].values,d.pat.values)[0]
   if False:
    ref=oldres[(oldres['mode']==mo)&(oldres.layer==label)&(oldres.gap==typ)].iloc[0]
    assert np.isclose(row[0],ref.beta)
   est=[]
   for pid in d.pat.unique():
    b=d.pat!=pid
    est.append(np.linalg.lstsq(Z[b],d.y.values[b],rcond=None)[0][1])
   res.append([mo,label,typ,len(d),d.pat.nunique(),*row,min(est),max(est),sum(np.sign(est)!=np.sign(row[0]))])
if pairs:pd.concat(pairs).to_pickle('private_observed_dist.pkl')
o=pd.DataFrame(res,columns='mode layer set n patients beta se df lower upper p min_loo max_loo flips'.split())
o['q']=o.groupby('set').p.transform(bh)
gz(o,'E02observed')
print(o[['mode','layer','set','patients','beta','q','flips']].to_string(index=False));print('END E02observed')

h=read0=table('out_review.tsv.gz')
print(h[h.id=='MN14531'][['contrast','beta','real_beta','three_beta','cr_beta','loo_no_order']])
for k,d in h.groupby('contrast'):
 w=d[d.qpeak<=.05]
 print(k, 'all peaks n up down', len(w), sum(w.beta>0),sum(w.beta<0))
print('all hits',h[h.qpeak<=.05].id.nunique())
print('classes',a[a.rep].Super_Class.value_counts().head(3))
print('paired direction',h.loc[h.qrep<=.05,['id','contrast','same','qpeak']].sort_values('qpeak').tail(4))
