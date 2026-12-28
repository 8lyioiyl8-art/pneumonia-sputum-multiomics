from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open("pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

assert sha(Path('pool.pkl'))=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
exec(part('assoc',77,101))
def readB(s):return table(B/s)
K=a.index[a.rep];V=v[K];O=ob[K].astype(float)
h,co,firstids=pickle.load(open(B/'fxh2_private.pkl','rb'))
d,drug,h0=pickle.load(open(B/'expos0.pkl','rb'))
adm,fr,cm,labs,er,ab,cult=pickle.load(open(B/'clin.pkl','rb'))
pair,px,po,pi=pickle.load(open(B/'unifiedP.pkl','rb'))
_,pp=pickle.load(open(B/'gate.pkl','rb'))
A['hx']=A.adm.map(h['main']['count']);A['med']=drug.sum(1,min_count=1);A['curb']=A.adm.map(pd.to_numeric(adm.set_index('admission_id').baseline_curb65_recorded,errors='coerce'))
A['psrc']=A.index.to_series().map(pair.set_index('i').src.astype(str).eq('91003').astype(int))
def repeated(t):return t[t.adm.duplicated(False)]
def mdesign(cols):
 z=np.column_stack(cols).astype(float);return z[:,np.r_[True,True,np.ptp(z[:,2:],axis=0)>1e-10]]
def fdr(tab,groups):
 tab['q']=tab.groupby(groups,dropna=False).p.transform(bh);return tab

def anch():
 links=readB('rr_E01_links.tsv')
 links=links[links.tier=='exact'].copy()
 links['id']=links.ID.map(a.key).map(a.loc[K].reset_index().set_index('key').iloc[:,0])
 links=links[links.pathway.isin(F.columns)&links.id.notna()].drop_duplicates(['pathway','id'])
 return links[['pathway','id']].rename(columns={'pathway':'f'})
pairs0=anch()
tax=pd.DataFrame([(k,N[k]) for k in S.columns],columns=['x','species'])
tax=tax[~tax.species.duplicated(keep=False)&tax.species.ne('?')]
car=readB('out_D04.tsv.gz');car=car[car.passQC==True].rename(columns={'function':'f'}).merge(tax,on='species')
trip=car.merge(pairs0,on='f').drop_duplicates(['x','f','id'])
print('dims pairs',pairs0.shape,'triples',trip.shape,trip.nunique().to_dict(),flush=True)

exec(part('assoc',102,140))
TX=log(S[trip.x.unique()]);TF=log(F);all1=V.iloc[:,0]*0+1
def singles(arg):
 x,f,m=arg
 ids=TX[x].dropna().index.intersection(TF[f].dropna().index)
 z=[];chg=[]
 for code,xx,yy,mask in [('XF',TX[x],TF[f],all1),('XM',TX[x],V[m],O[m]),('FM',TF[f],V[m],O[m])]:
  mx=xx.dropna().index.intersection(yy.dropna().index)
  for typ,ix in [('max',mx),('joint',ids),('observed',ids.intersection(O.index[O[m]>0]))]:
   for md in ['first','within']:
    r=runone((code,md,xx,yy.to_frame(),mask.to_frame(),ix,code!='XF',''))
    if r is not None:
     z.append([x,f,m,code,typ,md,len(ix),r[1],r[2],r[3],r[6][0],r[7][0],*r[4][0]])
    else:z.append([x,f,m,code,typ,md,len(ix),0,0,0,0,False,*[np.nan]*6])
 t=pd.DataFrame({'x':TX[x],'f':TF[f],'m':V[m].where(O[m]==1)})
 for g,i,j in allg:
  w=delta(t,i,j).dropna()
  sign=np.sign(w.to_numpy())
  chg.append([x,f,m,g,len(w),A.loc[w.index].pat.nunique(),(sign==1).all(1).sum(),(sign==-1).all(1).sum(),(sign==0).any(1).sum(),((sign!=0).all(1)&(sign.max(1)!=sign.min(1))).sum()])
 return z,chg
allg=list(spans(A));q=[];r=[]
with Pool(nc)as p:
 for z,c in p.imap_unordered(singles,trip[['x','f','id']].itertuples(index=False,name=None),chunksize=10):
  q+=z;r+=c
r=pd.DataFrame(r,columns='x f id period n patients all_up all_down any_tie mixed'.split())
assert (r.n==r[['all_up','all_down','any_tie','mixed']].sum(1)).all()
gz(r,'E06joint')
q=pd.DataFrame(q,columns='x f id pair subset mode available n patients varying real eligible beta se df lower upper p'.split())
q['key']=np.select([q.pair=='XF',q.pair=='FM'],[q.x+'~'+q.f,q.f+'~'+q.id],default=q.x+'~'+q.id)
q['setid']=np.where(q.subset=='max',q.key,q.x+'~'+q.f+'~'+q.id)
q['setid']=np.where((q.subset=='joint')&(q.pair=='XF'),q.key,q.setid)
q['setid']=np.where((q.subset=='joint')&(q.pair=='XM'),q.x+'~'+q.id,q.setid)
# Identical rows are one contrast, including multiple functions with identical library availability.
idx=q[q.eligible].drop_duplicates(['mode','pair','subset','key','n','patients','beta','se'])
idx=idx.copy();idx['q_local']=idx.groupby(['mode','pair','subset']).p.transform(bh)
q=q.merge(idx[['mode','pair','subset','key','n','patients','beta','se','q_local']],how='left',on=['mode','pair','subset','key','n','patients','beta','se'],validate='m:1')
gz(q,'E05')
print(q[q.eligible].groupby(['subset','mode','pair']).q_local.agg(['size','min']))
print('END E05')
