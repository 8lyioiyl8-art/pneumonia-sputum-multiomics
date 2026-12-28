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

print('h',type(h),list(h),type(h['main']),list(h['main']),type(co))
print('labs',type(labs),list(labs)[:9],type(er),list(drug),list(ab))
print('coverage',S.shape,S.isna().sum().sum(),S.sum(axis=1).describe(),S.min().min(),F.shape,SH.shape)
print('support',((S>0).groupby(A.pat).max().sum()>=10).sum(),(S.notna().sum()>=20).sum())
print('proteins',pp.primary.sum(),px.shape,po.shape,len(pair),len(set(px.columns)&set(U)))
for t in ('rr_D07','rr_E01_links','rr_network','rr_screen','rr_labmain','rr_H05','rr_H14','rr_labulous','rr_checked36'):
 u=readB(t+'.tsv');print(t,u.shape,list(u));print(u.iloc[0].to_dict().__str__()[:250])
print('orders',A.med.describe(),drug.shape,drug.isna().sum().sum())
print('DONE')
