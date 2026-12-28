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

import itertools
nodes=table('out_H14.tsv.gz')
keyed=pickle.load(open('private_edges.pkl','rb'))
cc=pd.factorize(A.adm)[0];pp0=pd.factorize(A.pat)[0]
age,sex,rd,off,day,seq=A.age.values,A.sex.values,A.rnd.values,A.off.values,A.day0.values,A.seq.values
gadr={}
def bits(num):
 return sum(1<<int(i) for i in set(num))
def make(k):
 ids,x,y,m,w,me,b=keyed[k]
 return (bits(ids),bits(pp0[ids]),bits(cc[ids]),bits(ids[m>0]),w)
bm={k:make(k) for k in keyed}
for row in nodes.itertuples():
 for node in [row.left,row.right]:gadr.setdefault(node,[]).append(row.edge)
def test(key,mask):
 ids,x,y,m,w,me,b=keyed[key]
 sel=mask[ids];i=ids[sel];x=x[sel];y=y[sel];m=m[sel]
 if w:
  t=cc[i];cnt=np.bincount(t);sel=cnt[t]>=2
  i=i[sel];x=x[sel];y=y[sel];m=m[sel]
 n=len(i);g=len(np.unique(pp0[i])) if w else n
 if g<20 or me and m.mean()<.5:return (g,0,np.nan)
 cols=[np.ones(n),x,age[i],sex[i]]
 if w:
  t=cc[i];mu=np.bincount(t,x)[t]/np.bincount(t)[t];cols[1]=x-mu
  if len(np.unique(pp0[i][abs(x-mu)>1e-10]))<10:return(g,0,np.nan)
  cols.extend([mu,rd[i]=='R2',rd[i]=='R3',off[i]])
 else:cols.append(day[i])
 if me:cols.append(seq[i])
 Z=mdesign(cols)
 if g<5*(Z.shape[1]-1):return(g,0,np.nan)
 xv,_,rank,_=np.linalg.lstsq(Z,y,rcond=None)
 if rank<Z.shape[1]:return(g,0,np.nan)
 return(g,int(xv[1]*b>0)+1,xv[1])
def worknode(node):
 import functools
 @functools.lru_cache(maxsize=18000)
 def check(k,m,cross):
  if m==bm[k][0] and not cross:return(bm[k][1].bit_count(),2,keyed[k][-1])
  keep=np.unpackbits(np.frombuffer(m.to_bytes(43,'little'),dtype='uint8'),bitorder='little')[:340].astype(bool)
  if cross and bm[k][4]:keep=np.isin(cc,cc[keep])
  return test(k,keep)
 rows=[]
 for i,j in itertools.combinations(gadr[node],2):
  a,b,c,d,w=bm[i];e,f,g,h,z=bm[j]
  joint=a&e;u=b&f;case=c&g;real=d&h;cross=w!=z
  if joint.bit_count()>=20 or (w and z and case.bit_count()>=20):
   left=check(i,joint,cross);right=check(j,joint,cross)
  else:left=right=(0,0,np.nan)
  rows.append([node,i,j,'cross' if cross else 'within' if w else 'first',u.bit_count(),case.bit_count(),joint.bit_count(),real.bit_count(),*left,*right])
 return rows
out=[];jobs=sorted(gadr,key=lambda k:-len(gadr[k]))
with Pool(nc) as pool:
 for i,block in enumerate(pool.imap_unordered(worknode,jobs,chunksize=2)):
  if block:out.append(pd.DataFrame(block,columns='node edge1 edge2 layer people admissions same_sample all_observed eligible1 match1 beta1 eligible2 match2 beta2'.split()))
  if i%500==0:print('node',i,flush=True)
e=pd.concat(out,ignore_index=True);e['both']=np.minimum(e.match1,e.match2)
assert len(e)==sum(len(l)*(len(l)-1)//2 for l in gadr.values())
gz(e,'H15')
e['new']=(e.edge1>=2000)|(e.edge2>=2000)
s=e.groupby(['layer','new','both']).agg(pairs=('edge1','size'),min_shared=('same_sample','min'),median_shared=('same_sample','median'),max_shared=('same_sample','max')).reset_index()
print(s.to_string(index=False));gz(s,'H15counts')
print('END OVERLAP')
