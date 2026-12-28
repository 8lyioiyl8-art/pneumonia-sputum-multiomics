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
exec(part('fxh2',154,160))
flags=readB('fxorder_private.tsv');flags=set(flags.loc[flags.clone|flags.ended,'admission_id'])
def lists():
 for gap,i,j in [('R1',A.index[A.rnd=='R1'],A.index[A.rnd=='R1']),('R2',A.index[A.rnd=='R2'],A.index[A.rnd=='R2']),('R3',A.index[A.rnd=='R3'],A.index[A.rnd=='R3']),*spans(A)]:
  t=A.loc[i].assign(last=j,days=A.loc[j,'day0'].values-A.loc[i,'day0'] if not gap.startswith('R') else A.loc[i,'day0'])
  b=t[t.adm.isin(firstids)]
  for key,x,other in groups('main',b):
   z=b.assign(x=x,other=other if other is not None else 0).dropna(subset=['x'])
   yield 'H03',gap,key,'history',z
  if gap in ('R2','R3'):continue
  pre=drug.loc[i];post=drug.loc[j].set_axis(i);new=(pre==0)&(post==1)
  for key in drug:
   if key=='unknown':continue
   for exp in ['prior','new']:
    if gap=='R1' and exp=='new':continue
    pos=pre[key].eq(1) if exp=='prior' else new[key]
    none=pre[key].eq(0)&post[key].eq(0)
    z=t.assign(x=pos.astype(float),other=pre.drop(columns=key).eq(1).sum(1),conew=new.drop(columns=key).sum(1))[pos|none]
    for method,u in [('primary',z),('unflagged',z[~z.adm.isin(flags)]),('noOtherNew',z[z.conew==0])]:
     if method=='noOtherNew' and exp!='new':continue
     yield 'H05',gap,key,exp+'_'+method,first(u)
def model(arg):
 level,gap,key,typ,b=arg; multi=key in ['count','systems'];n0,n1=[sum(b.x==i) for i in [0,1]]
 tier='primary' if min(n0,n1)>=10 or multi else 'explore' if level=='H05' and min(n0,n1)>=5 else 'coverage'
 if multi:n0=n1=None
 spec=[level,gap,key,typ,tier,len(b),n0,n1]
 if not len(b):return spec,None
 ii=b.index;jj=b['last'];u=V.loc[ii].values;y=V.loc[jj].values.copy();dy=not gap.startswith('R')
 m=O.loc[jj].values.copy();seq=A.loc[jj,'seq'].values.copy()
 if dy:y-=u;m*=O.loc[ii].values;seq-=b.seq.values
 x=b.x.to_numpy(float);g0=x==0;g1=x==1
 res=pd.DataFrame(dict(id=K,observed=m.sum(0),total=len(b),overall=y.mean(0)))
 if not multi:
  for g,l in [(g0,'0'),(g1,'1')]:
   res['obs'+l]=m[g].sum(0)
   if g.any():
    res['mean'+l]=y[g].mean(0);res['median'+l]=np.median(y[g],axis=0)
    res['q25_'+l],res['q75_'+l]=np.quantile(y[g],[.25,.75],axis=0)
 if tier=='coverage' or len(set(x))<2:return spec,res
 ok=m.mean(0)>=.5
 if not multi:ok&=(m[g0].sum(0)>0)&(m[g1].sum(0)>0)
 for name in ['crude','base','adjusted','observed','severity']:
  if name=='severity' and level=='H03':continue
  base=[np.ones(len(b)),x]
  if name!='crude':base+=[b.age,b.sex,b.days,seq]
  if name in ('adjusted','observed','severity'):
   base+=[b.other]
   if level=='H05' and dy:base+=[b.conew]
  if name=='severity':base+=[b.curb]
  mat=np.column_stack(base).astype(float);est=np.full((len(K),6),np.nan);nn=np.zeros(len(K),int);planned=np.zeros(len(K),bool)
  req=(name=='observed');adjbase=(level=='H05' and dy and name in ['adjusted','observed','severity'])
  if not (adjbase or req):
   groups1=[(np.ones(len(b),bool),np.where(ok)[0])]
  else:
   from collections import defaultdict
   bucket=defaultdict(list)
   for c in np.where(ok)[0]:bucket[(m[:,c]>0).tobytes() if req else b''].append(c)
   groups1=[(np.frombuffer(k,dtype=bool) if req else np.ones(len(b),bool),[c] if adjbase else cols) for k,cols in bucket.items() for c in (cols if adjbase else [0])]
  for take,cols in groups1:
   take=take&np.isfinite(mat).all(1)
   if len(cols)==0 or take.sum()<20 or (not multi and min(sum(g0&take),sum(g1&take))<(5 if tier=='explore' else 10)):continue
   Z=mat[take]
   if adjbase:Z=np.column_stack([Z,u[take,cols[0]]])
   Z=Z[:,np.r_[True,True,np.ptp(Z[:,2:],axis=0)>1e-10]]
   if take.sum()<5*(Z.shape[1]-1):continue
   planned[cols]=True;nn[cols]=take.sum()
   f=fit(Z,y[take][:,cols],None,hc=True)
   if f is not None:est[cols]=f
  for k,c in enumerate(['beta','se','df','lower','upper','p']):
   if name in ('adjusted','base') or k in (0,5):res[name+'_'+c]=est[:,k]
  res[name+'_n']=nn
  res[name+'_plan']=planned
 return spec,res
head='task period exposure type tier n n0 n1'.split()

orig=pd.concat([table(J/('out_groupHits'+k+'.tsv.gz')) for k in ['H03','H05']])
orig['period']=orig.period.astype(str)
print(orig[['id','task','type','period','exposure','tier','adjusted_beta','adjusted_q']])
r=[]
for g in lists():
 task,gap,key,typ,b=g
 z=orig[(orig.task==task)&(orig['type']==typ)&(orig.exposure==key)&(orig.period==gap)]
 if z.empty:continue
 for stage,df in [('B',pre),('C',post)]:
  K=z.id.unique();V=df[K];O=ob[K].astype(float)
  spec,u=model(g)
  for col,item in zip(head,spec):u[col]=item
  u['stage']=stage;r.append(u)
c=pd.concat(r)
assert len(c)==2*len(orig)
co=['id','task','period','type','exposure','n','n0','n1','observed','crude_beta','base_beta','adjusted_beta','adjusted_lower','adjusted_upper','observed_beta','stage']
out(c[co],'clinical')
print(c[co].round(5).to_string(index=False))
