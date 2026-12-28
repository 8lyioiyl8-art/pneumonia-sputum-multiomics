from pathlib import Path
import os,sys,hashlib,zipfile,pickle,io,collections,json
assert os.environ.get('SLURM_JOB_ID')
os.umask(0o077)
W=Path.cwd();P=W.parents[2];D=P/'06_Process/work';R=P.parent/'shared/06_Process/work/inputs_R12/COMMON_MATRIX_BUNDLES'
M=Path(__import__('os').environ['P23_DATA_HOME'])/'inputs/assays/metabolomics/sputum/ASSAY91004/Report'
MD=M/'results_origin/1_Quality_Control/1.3_DataPreprocess'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def lock():
 f=D/'P23_R77_LOCK_R1_SERVER_ONLY.pkl'
 assert sha(f)=='c4f5dad778280addd075fc2247791ea3e4a278a51ac5e713d52d0d37e29c8eeb'
 return pickle.loads(f.read_bytes())

import re
ev=Path(__import__('os').environ['P23_DATA_HOME'])/'base/environments/source/evn/envs'
for k in ['p1-clinical-statistics','p1-control']:
 sys.path.append(str(ev/k/'lib/python3.11/site-packages'))
import numpy as np,pandas as pd
def cols(code,mode):
 return pd.DataFrame(json.loads((R/f'MATRIX_BUNDLE_ASSAY{code}_CURRENT/product/{mode}_columns.json').read_bytes()))
q=zipfile.ZipFile('QP.zip')
def table(f):return pd.read_csv(f,sep='\t',low_memory=False)
def save(t,n):t.to_csv(n+'.tsv',sep='\t',index=False)
def report(n,t):print(n,t,flush=True)

L=lock()
by=L['by'];U=sorted(L['U'])
meta=json.loads((R.parent/'PORTFOLIO_FORMAL_METADATA_20261203_R1/P23/metadata.json').read_bytes())
A=pd.DataFrame([dict(i=i,s=by[i]['sample_id'],pat=by[i]['patient_id'],adm=by[i]['admission_id'],day=by[i]['sample_time'][:10],rnd=L['rr'][by[i]['analysis_round']]) for i in U]).set_index('i')
print('meta',list(meta.keys()),list(L['cov'][U[0]]))

assert sha(Path('gate.pkl'))=='cc262fcb5f0f735a8dbb21dc237cadccc6bc018f3be07f2045a713a1705664c5'
data,pp=pickle.load(open('gate.pkl','rb'))
pair,px,po,pi=pickle.load(open('unifiedP.pkl','rb'))
aa=pd.DataFrame(L['cov']).T.loc[U]
A['age']=aa.age_years.astype(float);A['sex']=(aa.sex=='male').astype(float);A['day0']=aa.elapsed_days.astype(float);A['off']=A.day0-A.groupby('rnd').day0.transform('median')
A['src']=aa.recorded_batch
for k,(a,r,v,ob) in data.items():
 A.loc[r.index,'seq']=r.order-r.order.mean();A.loc[r.index,'batch']=k
C=P/'05_Audit_Code/code';T=P/'03_Results/Tables'
def old(n):return (C/('P23_F25_20261221_'+n+'.py')).read_text(encoding='utf-8-sig')
def zread(n):return zipfile.ZipFile(D/('P23_F25_20261221_'+n+'.zip'))
def csv7(n):return pd.read_csv(P/('02_RawData/_metadata/P23_'+n+'_20261114_R1.csv'),dtype=str,keep_default_na=False)
def spans(a):
 for h,l in ('12','23','13'):
  u=a.reset_index().pivot(index='adm',columns='rnd',values='i').reindex(columns=['R'+h,'R'+l]).dropna()
  yield h+l,*u.values.T
def gz(df,n):df.to_csv('out_'+n+'.tsv.gz',sep='\t',index=False,float_format='%.10g',compression={'method':'gzip','compresslevel':2})

from scipy.stats import t as student,binomtest
from scipy.spatial.distance import braycurtis
def bh(p,m=None):
 p=np.asarray(p);i=np.where(np.isfinite(p))[0];i=i[np.argsort(p[i])]
 q=np.full(len(p),np.nan);q[i]=np.minimum(1,np.minimum.accumulate((p[i]*(m or len(p))/np.arange(1,len(i)+1))[::-1])[::-1]);return q
def ci(x,g,boot=True):
 x=np.atleast_1d(x);g=np.asarray(g);z=np.isfinite(x);x=x[z];g=g[z];u,c=np.unique(g,return_inverse=True);G=len(u);n=len(x)
 if G<2:return [n,G,np.mean(x)if n else np.nan]+[np.nan]*7
 b=x.mean();nn=np.bincount(c);s=np.bincount(c,weights=x);se=np.linalg.norm((s-nn*b)/np.sqrt(1-nn/n))/n
 a=nn/(n-nn);df=n*n/(np.sum(nn**2)+ (a@a)**2-np.sum(a**4)) if False else (n**2)/(np.sum(nn**2)+np.sum(nn*a)**2-np.sum((nn*a)**2))
 d=student.ppf(.975,df)*se
 l,h=np.nan,np.nan
 if boot:
  w=np.random.default_rng(20261223).multinomial(G,[1/G]*G,2000);l,h=np.quantile((w@s)/(w@nn),[.025,.975])
 return [n,G,b,se,df,b-d,b+d,2*student.sf(abs(b/se),df)if se>1e-14 else np.nan,l,h]
cc='n patients beta se df lower upper p boot025 boot975'.split()
def log(x):return np.log2(x+1e-6)

X,Y,N,tp,ad,sh=pickle.load(open('base.pkl','rb'))
S=X.reindex(U);F=Y.reindex(U);I=F.dropna().index
SH=pd.DataFrame({'Shannon':pd.Series(sh)}).reindex(U)
def first(a):return a.sort_values(['day','adm']).drop_duplicates('pat')
def delta(t,i,j):return t.reindex(j)-t.reindex(i).set_axis(j)
def site(t):
 ids=sorted(tp)
 return t.reindex([tp[i]for i in ids]).set_axis(ids)

_,n2=pickle.load(open('share.pkl','rb'))
z=A.loc[I,['pat','adm','rnd','off','age','sex']].copy();z['seq']=(A.loc[I,'batch']==2).astype(float)
v=pd.DataFrame({**{f'N2:{p}':pd.Series({i:n2[p,i][1] for i in I if (p,i)in n2})for p in F},**{f'top:{p}':pd.Series({i:n2[p,i][2] for i in I if (p,i)in n2})for p in F}})
save(z.join(v),'mixed40')
import subprocess
exe=ev/'p1-microbiome-statistics/bin/Rscript'
rhome=exe.parent.parent/'lib/R'
os.environ.update(R_HOME=str(rhome),R_SHARE_DIR=str(rhome/'share'),R_INCLUDE_DIR=str(rhome/'include'),R_DOC_DIR=str(rhome/'doc'),LD_LIBRARY_PATH=str(rhome/'lib')+':'+str(rhome.parent)+':'+os.getenv('LD_LIBRARY_PATH',''),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
libfix=W/'local_rlibs'
libfix.mkdir(exist_ok=True)
for l in rhome.parent.iterdir():
 if l.is_symlink() and not l.exists():
  src=l.parent/os.readlink(l).split('/')[-1]
  if src.is_file() and not (libfix/l.name).exists():(libfix/l.name).symlink_to(src)
os.environ['LD_LIBRARY_PATH']=str(libfix)+':'+os.environ['LD_LIBRARY_PATH']
exe=rhome/'bin/exec/R'
code=r"""
suppressPackageStartupMessages(library(lmerTest))
run=function(k,j){
 d=read.delim(paste0("mixed",k,j,".tsv"),check.names=FALSE)
 calc=function(i){
 b=d[1:7];b$y=d[[i]];b=b[is.finite(b$y),];b=b[duplicated(b$adm)|duplicated(b$adm,fromLast=TRUE),]
 G=length(unique(b$pat));a=length(unique(b$adm))
 out=data.frame(id=names(d)[i],batch=k,observed=j,contrast=c("12","23","13"),n=nrow(b),patients=G,admissions=a,rank=NA,fit="failed",se=NA,df=NA,beta=NA,p=NA,lower=NA,upper=NA,sd_pat=NA,sd_adm=NA)
 if(G<30||length(unique(b$rnd))<3)return(out)
 tryCatch({
 b$seq=as.numeric(scale(b$seq));b$age=as.numeric(scale(b$age))
 out$rank=qr(model.matrix(~rnd+off+age+sex+seq,b))$rank
 if(out$rank<7){out$fit="rank";return(out)}
 f=if(G<a) y~rnd+off+age+sex+seq+(1|pat)+(1|adm) else y~rnd+off+age+sex+seq+(1|adm)
 m=suppressWarnings(suppressMessages(lmer(f,data=b,REML=TRUE,control=lmerControl(optimizer="bobyqa"))))
 out$fit=if(isSingular(m))"boundary" else if(length(m@optinfo$conv$lme4$messages)) "warning" else "ok"
 vv=as.data.frame(VarCorr(m));out$sd_adm=vv$sdcor[vv$grp=="adm"];if(G<a)out$sd_pat=vv$sdcor[vv$grp=="pat"]
 for(l in 1:3){
 cc=rep(0,7);cc[2:3]=list(c(1,0),c(-1,1),c(0,1))[[l]]
 u=contest1D(m,cc,ddf="Satterthwaite",confint=TRUE)
 out[l,c("beta","se","df","p","lower","upper")]=unlist(u[1,c(1,2,3,7,5,6)])
 }
 out},error=function(e){out$fit=substr(conditionMessage(e),1,65);out})
 }
 z=do.call(rbind,parallel::mclapply(8:ncol(d),calc,mc.cores=as.integer(Sys.getenv('SLURM_CPUS_PER_TASK'))))
 print(table(z$fit));print(head(z,1))
 write.table(z,paste0("mfit",k,j,".tsv"),quote=FALSE,row.names=FALSE,sep="\t")
}
run(4,0)
"""
subprocess.run([str(exe),'--vanilla','-e',code],check=True)

o=table('mfit40.tsv');ok=o.p.notna()
assert np.allclose(student.sf(abs(o.beta/o.se),o.df)[ok]*2,o.p[ok],atol=1e-7)
o['type']=o.id.str.split(':').str[0]
o.loc[o.patients>=30,'q']=o[o.patients>=30].groupby('type').p.transform(bh)
print(o.groupby('type').q.agg(['size','count','min']))
gz(o,'D06mixed')

