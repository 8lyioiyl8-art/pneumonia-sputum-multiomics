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

def read(s):return pd.read_csv('out_'+s+'.tsv.gz',sep='\t',dtype={'x':str,'y':str})

import itertools
old=readB('rr_network.tsv')
q=read('H13');keep=q[q.status=='candidate'].copy()
print('network',len(keep),flush=True)
new=[]
for t in keep.itertuples():
 ty={'E03':'species','E04':'function','H09':'peak','H12':'peak'}[t.family]
 right={'H09':'lab','H12':'protein'}.get(t.family,'peak')
 new.append([t.key+2000,t.family,t.mode,ty+':'+t.x,right+':'+t.y,t.taxon,t.metabolite,t.beta,t.lower,t.upper,t.p,t.q,t.patients,np.sign(t.beta)])
z=pd.DataFrame(new,columns='edge source layer left right name_x metabolite beta lower upper p q patients sign'.split())
z=pd.concat([old,z],ignore_index=True).set_index('edge')
assert z.index.is_unique and not z.duplicated(['left','right','layer']).any()
gz(z.reset_index(),'H14')
q0=pd.concat([z.reset_index()[['edge','layer',c,'patients']].rename(columns={c:'node'}) for c in ['left','right']])
gz(q0.groupby(['node','layer']).agg(degree=('edge','size'),min_n=('patients','min'),max_n=('patients','max')).reset_index(),'H14nodes')
sc=read('H12scale').set_index('id').IQR
qs=q.set_index('key');lab=read('H09');lab=lab[(lab.q<=.05)&(lab['mode']=='first')]
aid=pd.Series(np.arange(len(A)),index=A.index)
codes=pd.factorize(A.adm)[0];pats=pd.factorize(A.pat)[0]
# Observations for the fitted primary estimates. First means first eligible match per person.
def mk(elem):
 ei,t=elem;x=t.left.split(':',1)[1];y=t.right.split(':',1)[1]
 if t.source=='E03' or t.source in ('D02_within','H11_first'):xx=log(S[x])
 elif t.source in ('E04','H08F'):xx=log(F[x])
 elif t.source=='H12':xx=V[x]/sc[x]
 elif t.source=='H09':xx=V[x]/lab.iloc[0].iqr
 if t.source in ('E03','E04'):yy=V[y];real=O[y]
 elif t.source=='D02_within':yy=log(F[y]);real=yy*0+1
 elif t.source in ('H11_first','H12'):yy=px.loc[y];real=po.loc[y]*(O[x] if t.source=='H12' else 1)
 else:yy=labs[y];real=O[x] if t.source=='H09' else yy*0+1
 b=A.assign(x=xx,y=yy,real=real).dropna(subset=['x','y'])
 b=first(b) if t.layer=='first' else repeated(b)
 assert b.pat.nunique()==t.patients,(ei,t.source,b.pat.nunique(),t.patients)
 return ei,(aid.loc[b.index].to_numpy(),b.x.to_numpy(),b.y.to_numpy(),b.real.to_numpy(),t.layer=='within',t.source in ('H09','H12','E03','E04'),t.beta)
with Pool(nc) as pool: keyed=dict(pool.imap(mk,z.iterrows(),chunksize=64))
pickle.dump(keyed,open('private_edges.pkl','wb'))
print('mapped',len(keyed),flush=True)
groups={k:list(g.edge) for k,g in q0.groupby('node')}
counts=[(k,len(l),len(l)*(len(l)-1)//2) for k,l in groups.items()]
print('pairs',sum(u[2]for u in counts),sorted(counts,key=lambda x:-x[2])[:4])
print('END NETWORK')
