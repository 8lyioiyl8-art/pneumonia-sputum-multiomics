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

aa=pd.DataFrame(L['cov']).T.loc[U]
A['age']=aa.age_years.astype(float);A['sex']=(aa.sex=='male').astype(float);A['day0']=aa.elapsed_days.astype(float);A['off']=A.day0-A.groupby('rnd').day0.transform('median')
A['src']=aa.recorded_batch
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

from scipy.special import stdtr
from multiprocessing import Pool
nc=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
def fit(x,y,g,pos=1,hc=False):
 n,m=x.shape
 if np.linalg.matrix_rank(x)<m:return None
 T=np.linalg.inv(x.T@x);w=T@x.T;b=w@y;e=y-x@b
 if hc:
  h=1-(x*w.T).sum(1)
  if min(h)<1.e-8:return None
  se=np.linalg.norm((w[pos]/h)[:,None]*e,axis=0);df=n-m
 else:
  gu,gi,c=np.unique(g,return_inverse=True,return_counts=True);order=np.argsort(gi);ids=np.r_[0,c.cumsum()]
  v=np.zeros((len(c),n));single=np.where(c==1)[0];sel=order[ids[single]]
  h=1-(x[sel]*w[:,sel].T).sum(1)
  if len(h) and min(h)<1e-8:return None
  v[single,sel]=w[pos,sel]/np.sqrt(h)
  for p in np.where(c>1)[0]:
   j=order[ids[p]:ids[p+1]];u,r=np.linalg.eigh(np.eye(c[p])-x[j]@w[:,j])
   if u.min()<1e-8:return None
   v[p,j]=r@((r.T@w[pos,j])/np.sqrt(u))
  vv=v@x;z=np.diag((v*v).sum(1))-vv@T@vv.T
  df=z.trace()**2/(z*z).sum();se=np.linalg.norm(v@e,axis=0)
 h=student.ppf(.975,df)*se;u=stdtr(df,-abs(b[pos]/np.where(se>1e-12,se,np.nan)))*2
 return np.column_stack([b[pos],se,np.full(len(se),df),b[pos]-h,b[pos]+h,u])


import gzip

from docx import Document
from docx.shared import Pt,Cm,RGBColor
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import openpyxl as xl
from openpyxl.styles import PatternFill,Font,Alignment
from openpyxl.utils import get_column_letter
from openpyxl.cell import WriteOnlyCell
def rd(n):return table('rr_'+n+'.tsv')
def fx(n):return table('fx_'+n+'.tsv')
def oldt(n):return table('out_'+n+'.tsv.gz')
plan=json.load(open('rrlist.json'))
decisions={
'A04':'26次有CURB-65，分时段的探索见严重程度表。主模型不作全员调整。',
'A05':'采用更新后的全病史编码。首次合格入院110人，0种11人、1种22人、至少2种74人、无法判定3人。',
'A07':'242份原始表已逐文件复核。以正式医嘱为准，同日无法定序者单列。',
'H01':'历史比较用于追溯。全病史描述和病种比较采用更新后的A05和H02，不按旧三类限制。',
'H02':'主定义51,552项有估计，另补6项低人数探索。涉及实测代谢物的比较归H03。',
'H04':'以1,125条正式医嘱为主，按可确定的日期排序。同日先后剔出精确时序推断。',
'H05':'已复查16类。新增和起点已有分别报告。排除31次入院仅为敏感性分析。药物与代谢物仍待统一口径。',
'H08':'已复核70项通路与同期检验的原候选，7项进入同期候选网络，检验均为球蛋白。',
'H10':'首日通路检出4项、连续丰度3,033项已回查。检出与持续阳性丰度分别解释，均不进入本次候选网络。',
'H11':'首日87项原候选均完成病史复核。2项通过本次附加条件。此处只解释同期关系。',
'H13':'已复核非代谢组的调整及影响因素。实测代谢物相关模型待回复。',
'H14':'同期候选9条、局部纵向候选1,130条。加入实测代谢物时按新定量范围重新筛选。',
'H15':'已核对局部纵向和首日蛋白、同期检验的共同观察。涉及代谢物的交集待更新。',
'D02':'1,785项原关联已复算。分时段的个体变化与单个层面的平均变化分别列示。',
'D07':'1,785项原关联逐项对接共享基因家族、合格MAG、功能贡献与两部位对比。见BCD表。',
'E01':'结构与反应映射已更新。2,339个编号有可追溯方程，1个仅核到编号和功能。定量矩阵确定后更新峰可用范围。',
'P04':'107对来自97人，全部按首日同期关联解释。首日血浆无纵向任务。',
'B07':'健康咽部只作横断面参照。没有健康痰液比较任务。',
'C08':'比较宏基因组功能，咽部没有实测代谢组比较任务。'}
wait=set('M04 M05 M07 M08 C01 C02 C03 C04 E02 E03 E04 E05 E06 E07 H03 H09 H12'.split())
def state(k):
 if k in wait:return '待代谢组答复'
 if k in ['H05','H13','H14','H15']:return '分项完成，含代谢物部分待接入'
 if k=='E01':return '已扩展，1个方程未核实'
 if k in ['A05','H01','H02','A07','A04','H04','H08','H10','H11','D02','D07']:return '本次更新或复核'
 return '沿用首轮结果'
rows=[]
for k,(name,target,place,orig,detail,ref) in plan.items():
 note=decisions.get(k,('保留原核查或试算。待确认最终矩阵、处理步骤与适用范围后判断能否沿用。' if k in wait else '保留首次结果及原适用人群。'))
 rows.append([k,name,state(k),note,target,place,orig,detail,ref])
audit=pd.DataFrame(rows,columns=['编号','分析内容','当前状态','本次判断','方案输出','对应位置','首次回查原记录（历史）','首次回查说明（历史）','首轮索引'])
save(audit,'rr_audit_checked');assert sha(Path('rr_audit_checked.tsv'))==sha(Path('rr_audit.tsv'))
print(audit['当前状态'].value_counts())

