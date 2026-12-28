import sys
sys.modules['numexpr']=sys.modules['bottleneck']=None
from pathlib import Path
J=Path('../P23_S7_pool_20261223_R1')
L=Path('../P23_SV_20261225_R1')
from pathlib import Path
import os,sys,pickle,hashlib,json
assert os.getenv('SLURM_JOB_ID')
B=Path.cwd().parent/'P23_S7_20261223_R1'
def part(name,s,t):
 return '\n'.join((B/(name+'.py')).read_text().splitlines()[s-1:t])+'\n'
exec(part('assoc',1,20)+part('assoc',22,31)+part('assoc',35,36)+part('assoc',44,75).replace("open('base.pkl'","open(B/'base.pkl'"))
a,v,ob,A=pickle.load(open(J/"pool.pkl","rb"))
assert v.shape==(340,1645) and v.index.equals(A.index) and (a.rep<=a.ok).all()

assert sha(Path(J/'pool.pkl'))=='f8da3eed14285fd4909f2b416e8fda08626f649364aa1e739f19a1f8c55022e9'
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

exec(part('assoc',102,144).split('def work')[0])

def out(x,k):pd.DataFrame(x).to_csv('results/'+k+'.tsv',sep='\t',index=False,float_format='%.12g')
pre=pd.read_pickle('noneV.pkl')[K];post=pd.read_pickle('afterV.pkl')[K]
assert (V==post).all().all()

df=table(Path('../P23_SV_20261225_R1')/'res/E13_final6f.tsv')
nodes=table(J/'out_H14.tsv.gz').set_index('edge')
base=pickle.load(open(J/'private_edges.pkl','rb'))
cc=pd.factorize(A.adm)[0];pp0=pd.factorize(A.pat)[0]
age,sex,rd,off,day,seq=A.age.values,A.sex.values,A.rnd.values,A.off.values,A.day0.values,A.seq.values
src=(J/'P23_unified_overlap_R1.py').read_text()
exec(src[src.index("def test("):src.index("def worknode(")])
pidx=first(A.loc[V.index.intersection(px.loc[pp.index[pp.primary]].T.index)]).index
r=df[['edge1','edge2','layer','people','admissions','same_sample','all_observed','s1','s2','菌种','通路','代谢峰','血浆蛋白','beta1','beta2']].copy()
for stage,M in [('B',pre),('C',post)]:
 sc=M.loc[pidx].quantile(.75)-M.loc[pidx].quantile(.25)
 keyed={}
 for i in set(r.edge1)|set(r.edge2):
  t=nodes.loc[i];ii,x,y,m,w,me,b=base[i]
  if t.source in ('E03','E04'):y=M[t.right.split(':')[1]].values[ii]
  elif t.source=='H12':
   k=t.left.split(':')[1];x=M[k].values[ii]/sc[k]
  else:assert t.source=='D02_within'
  keyed[i]=(ii,x,y,m,w,me,b)
 for j,t in r.iterrows():
  sel=np.intersect1d(keyed[t.edge1][0],keyed[t.edge2][0])
  assert len(sel)==t.same_sample
  mask=np.zeros(len(A),bool);mask[sel]=True
  for k in [1,2]:
   edge=t['edge'+str(k)]
   n,ok,b=test(edge,mask)
   r.loc[j,stage+str(k)]=b
   r.loc[j,'n'+str(k)]=n
   if np.isnan(b) and len(sel)==len(keyed[edge][0]):
    ids,x,y,m,w,me,ref=keyed[edge]
    if stage=='C':r.loc[j,stage+str(k)]=ref
r['d1']=abs(r.C1-r.beta1);r['d2']=abs(r.C2-r.beta2)
r['flip1']=r.B1*r.C1<0;r['flip2']=r.B2*r.C2<0
out(r,'network')
print(r.groupby(['layer','代谢峰']).agg({'edge1':'size','B1':'count','B2':'count','d1':'max','d2':'max','flip1':'sum','flip2':'sum'}))
print(r[(r['菌种']=='Rothia mucilaginosa')|(r['通路']=='COLANSYN-PWY')|(r.flip1|r.flip2)][['菌种','通路','代谢峰','same_sample','all_observed','B1','C1','B2','C2']].head(11).round(4).to_string(index=False))
