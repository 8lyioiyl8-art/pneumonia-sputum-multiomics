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

import math
wb=xl.Workbook(write_only=True)
def write(name,t):
 ws=wb.create_sheet(name);ws.freeze_panes='B2'
 ws.sheet_view.showGridLines=False
 ws.auto_filter.ref='A1:'+get_column_letter(len(t.columns))+str(len(t)+1)
 for i,c in enumerate(t.columns,1):
  ws.column_dimensions[get_column_letter(i)].width= (46 if i>1 else 23) if name=='阅读说明' else (13 if i==1 else 43) if name=='65项' else 48 if c in ['names','equation','lab','right','left','Name','item','sha256']else 30 if c in ['x','y','name_x','function','drug','pathway','reaction','name','InChI Key','key','node','ref_name','reason'] else max(14,len(str(c))+4)
 def cell(x):
  b=WriteOnlyCell(ws,value=str(x));b.fill=PatternFill('solid',fgColor='18546B');b.font=Font(name='微软雅黑',size=10,bold=True,color='FFFFFF');return b
 ws.append([cell(v) for v in t.columns])
 for i,r in enumerate(t.itertuples(index=False,name=None),2):
  row=[]
  for x in r:
   if pd.isna(x):x=None
   if isinstance(x,str) and x.startswith(('=','+','@')):x="'"+x
   if name in ('65项','阅读说明','51个反应'):
    b=WriteOnlyCell(ws,value=x);b.alignment=Alignment(vertical='center',wrap_text=True)
    if i%2==0:b.fill=PatternFill('solid',fgColor='EAF4F6')
    x=b
   row.append(x)
  if name in ('65项','阅读说明','51个反应'):ws.row_dimensions[i].height={'65项':135,'阅读说明':66,'51个反应':110}[name]
  ws.append(row)
g=[['65项','逐项查第七部分R1方案和原结果。以当前状态、本次判断为准。','M为代谢组，P为蛋白组，A为队列，B为群落，C为代谢与功能，D为归属，E为跨组学，H为临床。'],['队列与病史','首次合格入院按人计数。R1、R2、R3为登记轮次。12、23、13表示轮次区间。','count为病种数，systems为系统数。main为主定义，dx为诊断补充，strict为限制定义。'],['医嘱','临时与长期医嘱全部保留。code为无身份信息核查序号。','Rx为对应医嘱数，exact为逐行匹配数。敏感性排除不回写医嘱。'],['同日时序','dated先后可判。before同日先用药，after同日先采痰。n1新增，n0未用。','q_exploratory是探索模型内的BH校正。原模型的q见明细包fx_H05_effect。'],['反应和身份','exact为结构键完全匹配。proton_only仅质子化标志不同。review暂存，no_link未匹配。','候选不代表实测丰度有统计关联。previous为回查前的注释状态。classification是本轮结论。'],['网络','within为同次入院内，first为首次同日。edge为本轮索引。按编号查相应明细。','患者交集复核的原q仅用于指向原始模型。p、lo、hi是当前模型的检验及区间，不代表重新通过FDR。'],['估计与缺失','n指观测数，patients或people指独立人数。beta为系数。lo及hi为95%置信限。','空白表示缺失、不可估或不适用。sparse样本不足，constant协变量恒定，singular模型不可辨识。'],['H13','base原模型，common共同人群，old旧词条计数，new同人更新病史，hx全部可用新病史，med已知用药类别数。','both共同调整，observed仅实测并共同调整，technical加入来源，curb加入评分，unflagged排除敏感性人群。'],['证据检索','来源包括MetaNetX 4.5、4.4、4.1及3.2，详见明细包版本表。','RXN-21092仅核到条目。https://solcyc.sgn.cornell.edu/ECOLI/NEW-IMAGE?object=RXN-21092&type=REACTION']]
write('阅读说明',pd.DataFrame(g,columns=['分区','读法','补充说明']))
write('65项',rd('audit'))
for n,k in [('同一54人','loo'),('同期网络','network'),('临床与局部交集','labpairs'),('蛋白与局部交集','cross'),('原始医嘱','order'),('时序假设','timing'),('起点用药36项','H05_36'),('病史负担','fx_H02_burden'),('小组探索','H02'),('严重程度','severity'),('病史病种','fx_H02_frequency'),('药类','fx_H05_classes'),('新增人数','fx_H05_support'),('51个反应','E01_51'),('全部特征','E01_features'),('结构关系','E01_links'),('模型复核','H13_summary'),('检验复查','labs'),('通路连续丰度','H10a'),('病原检测','out_H06'),('检验覆盖','out_H07audit'),('局部纵向网络','network'),('逐项筛选','screen'),('基因组支持','D07'),('节点','network_nodes')]:
 t=fx(k[3:]) if k.startswith('fx_') else oldt(k[4:])if k.startswith('out_')else rd(k)
 if k=='network':t=t[t.layer.eq('first'if n=='同期网络'else 'within')]
 if k=='D07':t=t[['edge','x','name_x','y','patients','beta','lower','upper','q','shared','sharedQC','peopleQC','retain']]
 if k=='E01_features':t=t[['ID','Name','mode','classification','exact','proton_only','review','InChI Key','KEGG ID','HMDB ID','result']].rename(columns={'result':'previous'})
 write(n,t)
wb.save('rr.xlsx')
z=xl.load_workbook('rr.xlsx',read_only=True)
for n,v in [('65项',65),('同一54人',10),('原始医嘱',242),('51个反应',51),('全部特征',1645),('通路连续丰度',3033),('局部纵向网络',1130),('同期网络',9)]:
 assert sum(1 for r in z[n].values)==v+1
print('workbook',len(z.sheetnames))

