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

d0=pd.read_csv(J/'out_E05.tsv.gz',sep='\t',dtype={'x':str})
d0=d0[d0.subset.eq('joint')].copy();tr=d0[['x','f','id']].drop_duplicates()
T=log(S[tr.x.unique()]);U=log(F)
def one(t):
 x,f,k=t;ix=T[x].dropna().index.intersection(U[f].dropna().index)
 rows=[]
 for code,xx in [('XM',T[x]),('FM',U[f])]:
  for md in ['first','within']:
   r=runone((code,md,xx,pre[[k]],O[[k]],ix,True,''))
   if r is not None:rows.append([x,f,k,code,md,r[1],r[2],r[7][0],*r[4][0]])
 return rows
z=[]
with Pool(nc) as pool:
 for w in pool.imap_unordered(one,tr.itertuples(index=False,name=None),chunksize=20):z+=w
q=pd.DataFrame(z,columns='x f id pair mode n patients eligible b s dfb lo hi pB'.split())
s=d0.merge(q,how='left',on=['x','f','id','pair','mode','n','patients'],suffixes=('','2'))
for col,h in [('b','beta'),('s','se'),('lo','lower'),('hi','upper'),('pB','p'),('eligible2','eligible')]:s.loc[s.pair=='XF',col]=s.loc[s.pair=='XF',h]
assert ((s.eligible==True)==s.eligible2.eq(True)).all()
by=['mode','pair','key','n','patients','beta','se']
t=s[s.eligible].drop_duplicates(by).copy()
print('dedup',len(t),len(s[s.eligible].drop_duplicates(by[:-2]+['b','s'])))
print(t.groupby(['mode','pair']).size())
t['qB']=t.groupby(['mode','pair']).pB.transform(bh)
s=s.merge(t[by+['qB']],on=by,how='left',validate='m:1')
res=s.groupby(['x','f','id','mode']).agg(B=('qB','max'),C=('q_local','max'),n=('eligible','sum'),qok=('qB','count')).reset_index()
res['before']=(res.B<=.05)&(res.n==3)&(res.qok==3);res['after']=(res.C<=.05)&(res.n==3)
print(res.groupby('mode').agg({'before':'sum','after':'sum','n':lambda x:sum(x==3)}))
r=s.merge(res[res.before|res.after],on=['x','f','id','mode'])
r['species']=r.x.map(N);out(r,'triples')
print(r[r.after][['species','id','f','pair','patients','b','qB','beta','q_local']].round(5).to_string(index=False))
out(res,'tripscope')
