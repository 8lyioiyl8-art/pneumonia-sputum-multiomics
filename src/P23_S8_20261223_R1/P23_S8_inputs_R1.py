from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
J=Path.cwd().parent/'P23_S7_pool_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
exec(part('assoc',77,101))
def loadp(f):return pickle.load(open(f,'rb'))
a,v,ob,A=loadp(J/'pool.pkl')
h,co,firstids=loadp(B/'fxh2_private.pkl')
_,drug,_=loadp(B/'expos0.pkl')
adm,fr,cm,labs,er,ab,cult=loadp(B/'clin.pkl')
pair,px,po,pi=loadp(B/'unifiedP.pkl')
A['hx']=A.adm.map(h['main']['count'])
assert sha(J/'pool.pkl')=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
inputs=[B/f for f in 'assoc.py base.pkl strata.pkl fxh2_private.pkl expos0.pkl clin.pkl unifiedP.pkl fx_E01_membership.tsv'.split()]+[J/f for f in 'pool.pkl private_joined_dist.pkl out_E02check.tsv.gz out_E01pairs.tsv.gz'.split()]
def freeze():return {str(f.relative_to(W.parent)):sha(f)for f in inputs}

inputs.extend([B/'share.pkl',B/'gate.pkl'])

assert all(freeze()[k]==vv for k,vv in json.loads(Path('inputs.json').read_text()).items())
Path('freeze.json').write_text(json.dumps(freeze(),indent=2))
_,pp=loadp(B/'gate.pkl'); print('P',pp.primary.sum(),px.min().min(),px.max().max(),po.dtypes.value_counts())
mm,share=loadp(B/'share.pkl');assert len(share)==64148
D=loadp(J/'private_joined_dist.pkl').set_index(['adm','gap','mode','layer'])
S0=S.fillna(0)
rank=S0.idxmax(axis=1);top=S0.max(axis=1)
marg=top-np.partition(S0.values,-2,axis=1)[:,-2]
print('ties',sum(marg==0))
H=drug.drop(columns=['unknown'],errors='ignore')
print(H.shape,'drug missing',H.isna().sum().sum(),A.hx.isna().sum())
def score(i):return (float((H.loc[i]==1).sum()) if H.loc[i].notna().all() else np.nan)
allp=[];long=[];Fs=F.div(F.sum(axis=1),axis=0)
K=a.index[a.rep];M=v[K];O=ob[K].astype(float)
Q=pd.DataFrame({'miss':1-O.mean(1),'intensity':M.median(axis=1),'rich':(S0>0).sum(1),'load':F.sum(axis=1,min_count=1)})
for gap,ii,jj in spans(A):
 for i,j in zip(ii,jj):
  x=A.loc[i];y=A.loc[j];r=dict(pat=x.pat,adm=x.adm,i=i,j=j,age=x.age,sex=x.sex,hx=x.hx,gap=gap,day=y.day0-x.day0,seq=y.seq-x.seq,pre=score(i),added=float(((H.loc[i]==0)&(H.loc[j]==1)).sum()) if np.isfinite(score(i)+score(j)) else np.nan,first=int(x.adm in firstids),switch=int(rank[i]!=rank[j]),top0=top[i],margin=marg[i],margin2=marg[j],dom=abs(top[i]-top[j]),shan=abs(sh[i]-sh[j]),bc=braycurtis(S0.loc[i],S0.loc[j]))
  r.update({col:abs(Q.at[i,col]-Q.at[j,col])for col in Q})
  for mode in ['POS','NEG']:
   u=D.loc[(x.adm,gap,mode,'species')];assert np.isclose(u.x,r['bc'])
   r[mode]=u.y
  if i in I and j in I:
   r['fc']=braycurtis(F.loc[i],F.loc[j]);r['norm']=braycurtis(Fs.loc[i],Fs.loc[j])
   assert np.isclose(r['fc'],D.loc[(x.adm,gap,'POS','function')].x)
   for f in F:
    if (f,i) not in share or (f,j) not in share:continue
    b,n,t,s,w=share[f,i];c,nx,tx,sx,wx=share[f,j]
    tv=1-sum(min(vv,c.get(k,0))for k,vv in b.items())
    lead=set(k for k in b if b[k]==t);lead2=set(k for k in c if c[k]==tx)
    frac=abs(log(F.at[j,f])-log(F.at[i,f]))
    long.append([len(allp),f,max(tv,0),float(lead!=lead2)if len(lead)==len(lead2)==1 else np.nan,abs(tx-t),abs(nx-n),frac,abs(np.log2(F.at[j,f]/F.at[i,f])) if min(F.at[i,f],F.at[j,f])>0 else np.nan,min(s/w,sx/wx),min(len(b),len(c)),t,tx,n,nx])
  allp.append(r)
d=pd.DataFrame(allp);l=pd.DataFrame(long,columns='row f tv lead conc n2 frac fold cover nsp t0 t1 n0 n1'.split())
assert len(d)==317 and len(d.dropna(subset=['fc']))==311 and l.tv.between(0,1).all()
def enrich(d,l):
 g=l.groupby('row')
 return d.drop(columns=['tv','lead','conc','n2','frac','cnt'],errors='ignore').join(g[['tv','lead','conc','n2','frac']].mean()).join(g.size().rename('cnt'))
d=enrich(d,l)
for m,t in [('multi',l[l.nsp>=2]),('wide',l[l.cover>=.5])]:d[m]=t.groupby('row').tv.mean()
print('cover',l.cover.describe(),d.cnt.describe(),d.groupby('gap').agg({'switch':['size','sum'],'tv':['mean','count'],'first':'sum','lead':'mean','fc':'mean','norm':'mean','bc':'mean'}).to_string())
print('absent',d.isna().sum())
tri=A.reset_index().pivot(index='adm',columns='rnd',values='i').dropna()
st=tri.apply(lambda x:x.map(rank))
state=np.select([st.nunique(axis=1)==1,st.R1==st.R3,st.R2==st.R3,st.R1==st.R2],['same','return','early','late'],'all')
print('states',pd.Series(state).value_counts())
assert (state=='same').sum()==58
d['state']=d.adm.map(dict(zip(st.index,state)))
d.to_pickle('private_pairs.pkl');l.to_pickle('private_long.pkl')
for col in ['sentinel','actual']:pass
print('END BUILD')
