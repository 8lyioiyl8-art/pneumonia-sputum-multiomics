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

t=table('results/mixed.tsv')
r=table(J/'out_C03.tsv.gz');r=r[(r.set=='all')&r.rep]
key=['id','contrast']
f=['beta','lower','upper','qrep','fit']
s=t[t.set=='before'][key+f].merge(t[t.set=='after'][key+f],on=key,suffixes=('B','C'),validate='1:1').merge(r[key+f],on=key,validate='1:1')
print(len(s),s[[*f[:4]]].sub(s[[k+'C' for k in f[:4]]].set_axis(f[:4],axis=1)).abs().max())
print(pd.crosstab(s.qrepB<=.05,s.qrepC<=.05))
print('orig vs C',sum((s.qrep<=.05)!=(s.qrepC<=.05)))
s=s[s.qrep<=.05].copy();assert len(s)==28
sh=table('../P23_QC45_20261225_R1/results/shift.tsv')
rr=sh[sh.type=='shift'].rename(columns={'ID':'id','beta':'shift'})
s=s.merge(rr[key+['stays','people','shift','lo','hi','q28']],on=key,validate='1:1')
ids=table(B/'POSM01.tsv').dropna(subset=['i']).set_index('i').sort_index()
up=pd.DataFrame(np.load('../P23_QC45_20261225_R1/early.npy'),index=table(J/'out_M08.tsv.gz').id,columns=table(MD/'meta.data_pos_norm.tsv').columns[1:])
for j,b in s.iterrows():
 a1,a2=['R'+n for n in str(b.contrast)]
 df=ids.reset_index().pivot(index='adm',columns='rnd',values='i')[[a1,a2]].dropna()
 x,y=df[a1],df[a2]
 def delta0(w):return w.loc[y].values-w.loc[x].values
 z=up.loc[b.id,ids.name].set_axis(v.index)
 da=delta0(np.log10(z.where(z>0)));db=delta0(pre[b.id]);dc=delta0(post[b.id])
 assert np.nanmax(abs(da-db))==0 and sum(np.isfinite(da))==b.stays
 s.loc[j,'deltaBC']=np.nanmean(np.where(np.isfinite(da),dc-db,np.nan))
 s.loc[j,'direction']=np.sign(b.betaB)==np.sign(b.betaC)
print('recheck',max(abs(s.deltaBC-s['shift'])),s.direction.sum(),s.id.nunique(),sum(s.q28<.05))
out(s,'comparisons')
print(s[['id','contrast','betaB','betaC','qrepB','qrepC','stays','shift','q28']].round(5).to_string(index=False))
