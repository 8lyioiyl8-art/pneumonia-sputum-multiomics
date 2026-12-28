import os,zipfile,hashlib,json,re,sys,csv
from pathlib import Path
assert os.getenv('SLURM_JOB_ID')
import openpyxl as xl
from openpyxl.styles import Alignment,PatternFill,Font
from openpyxl.utils import get_column_letter as L
from PIL import Image
import docx
m=json.load(open('final.json'));R=json.load(open('ref.json'))
wb=xl.Workbook();w=wb.active;w.title="表1"
for s in m['t'].splitlines()+[m['f']]:w.append(s.split('|'))
def style(w,widths):
 w.freeze_panes='B2';w.sheet_view.showGridLines=False
 for j,l in enumerate(widths,1):w.column_dimensions[L(j)].width=l
 for j,row in enumerate(w.rows,1):
  g=row[1].value==None and row[0].value
  if g:w.merge_cells(start_row=j,start_column=1,end_row=j,end_column=len(row))
  for c in row:
   c.alignment=Alignment(wrap_text=True,vertical='center')
   c.fill=PatternFill('solid',fgColor='183E59' if j==1 else 'D1EBED' if g else 'FFFFFF' if j%2 else 'F1F5F9')
   c.font=Font(name='微软雅黑',size=10,bold=bool(j==1 or g),color='FFFFFF' if j==1 else '183E59')
  w.row_dimensions[j].height=85 if len(str(row[0].value))>80 else (44 if w.title in ['索引','字段'] else 25)
style(w,[36,15,19,36]);wb.save('Table1.xlsx')
book=xl.Workbook();w=book.active;w.title='索引';w.append(['补表','内容','分册','数据页或附件键','行数','位置','观察单位'])
found=set();sheets=0
with zipfile.ZipFile('Full.zip') as z:
 for i in range(1,6):
  name=f'V{i}.xlsx';b=xl.load_workbook(name,read_only=True);sheets+=len(b.sheetnames)-1
  for no,n,key,nr,where,unit in list(b['目录'].values)[1:]:
   found.add(int(no[1:]));w.append([no,n,'V'+str(i),key,nr,where,unit])
   if where=='全表附件':assert no+'/'+key+'.tsv.gz' in z.namelist(),key
   else:assert b[key].max_row==nr+1,(no,key)
  b.close()
 print('audit',sheets,len(z.namelist()),len(found));assert len(found)==42
style(w,[10,23,10,39,13,22,69])
w=book.create_sheet('字段')
for s in """数据|使用说明
V1–V5|五册按S1–8、S9–20、S21–27、S28–34、S35–42排列。册内目录可跳转数据页。表号不足两位时以0补齐。不同模型的行数不可相加。
全表附件|按索引内的表号和键打开对应的tsv.gz。以制表符分隔，按UTF-8读取。摘录和全表对应同一检验集合，统计全数使用全表。
分子注释与基因组及关联明细|S10_taxonomy为物种字典。S21_subset为13条通路的家族补充。S22_MAG为6,408个组装基因组，S22_family为通路和功能家族匹配记录。匿名行号仅在各自数据表内使用。
S23_all|names为物种编号，pathway为通路，n为观察数，g为独立患者数，var为有效变异指标。估计列为斜率、标准误、自由度、置信限和概率值。
S30_three及S30_match|原三项同日检验模型与扩展范围分别报告。旧范围的分母为57、56、62人。扩展范围为58、57、63人。
S31|eligible为初步筛选。S31附页另列首次同日覆盖、两个来源的实测记录和最终蛋白范围。
P23_S7_ModelMatrices_final_20261223_R3.zip|原模型矩阵。E03为物种，E04为通路，E06为变化量，E07为咽痰差，H12为蛋白。names为行，y为列。est依次为斜率、标准误、自由度、95%置信限和P值。读取q列时采用各自完整检验集合。
E04_first|按721,688个组合校正，49个不可估通路见out_failures。det为检出状态，pos为限定检出。within为同次入院内偏差，means为入院序列均值项。
S35–42|sequence为匿名入院序列，pair为标本对。switch表示优势菌更替，lead为主要贡献菌更替比例，bc、fc和tv分别为群落组成、功能谱、物种贡献分布距离。
S42|共同患者、同次入院、同份痰液和全部实测分别计数。图6f同期边号5253和155165，纵向边号398和51516。""".splitlines():w.append(s.split('|'))
style(w,[45,118])
w=book.create_sheet("S21_耐药相关注释")
for rr in [['对象','数目','计量单位'],['痰液文库',340,'份'],['已完成但无注释',10,'份'],['耐药相关注释',7185,'条'],['可定位到一个原始分箱',2504,'条'],['未定位到原始分箱',4681,'条']]:w.append(rr)
style(w,[32,20,20])
for i in [14,15,17,25,35,55,57]:
 w=book.create_sheet('图表数值_'+str(i))
 for rr in R[str(i)]:w.append(rr)
 style(w,[42]+[32]*(w.max_column-1))
book.save('Index.xlsx')
for f in ['Full.zip','Support.zip','Figures.zip','Results.docx','Supplement.docx']:
 with zipfile.ZipFile(f) as z:assert not z.testzip()
for f in ['F'+str(i)for i in range(1,7)]+['S%02d'%i for i in range(1,26)]+['GA']:
 im=Image.open(f+'.png');assert im.width>2000;im.verify();assert Path(f+'.pdf').read_bytes().startswith(b'%PDF')
for n in ['Results','Supplement']:
 d=docx.Document(n+'.docx')
 for sh in d.inline_shapes:assert sh.width.cm<=16.9 and sh.height.cm<19
print('QA complete')
import os,sys,pickle,json,zipfile,re,hashlib,importlib.util
from pathlib import Path
assert os.getenv('SLURM_JOB_ID')
W=Path.cwd();B=W.parent/'P23_S7_20261223_R1';J=W.parent/'P23_S7_pool_20261223_R1';S=W.parent/'P23_S8_20261223_R1'
def get(f):return pickle.load(open(f,'rb'))
sys.modules['numexpr']=sys.modules['bottleneck']=None
import pandas as pd,numpy as np

def T(k):
 f=next(i for r in [J,B,S] for i in (r/('out_'+k+'.tsv.gz'),r/(k+'.tsv')) if i.exists())
 return pd.read_csv(f,sep='\t',low_memory=False)
R=json.load(open('ref.json'))
def r(i):return R[str(i)][1:]
a,v,ob,A=get(J/'pool.pkl');X,Y,N,tp,ad,sh=get(B/'base.pkl');df,y=get(B/'ph.pkl');bc=get(B/'bc.pkl')
d=get(S/'private_pairs.pkl');l=get(S/'private_long.pkl')
d['gap']=d.gap.astype(str);t=d[d.gap!='13'].dropna(subset=['lead']).copy()
hx,co,firstids=get(B/'fxh2_private.pkl');adm,fr,cm,labs,er,ab,cult=get(B/'clin.pkl')

import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
P=df[df.analysis_set.str.startswith('肺炎')].rename(columns={'admission_id':'adm','patient_id':'pat'}).copy()
P['rnd']=P.analysis_round.map(dict(zip(['第一轮','第二轮','第三轮'],['R1','R2','R3'])))
xx=pd.concat([X,pd.DataFrame(get(B/'brack.pkl')[0]).T]).fillna(0)
rs=['R1','R2','R3'];gaps=['12','23','13'];fv=[i[0]for i in r(14)]
fs=[i[0]for i in r(55) if i[1:3]==['N2','13']]
F=Y.reindex(A.index).dropna()
ss=pd.Series(sh);fn=pd.read_csv(B/'out_functions.tsv',sep='\t').set_index('id').name
def wid(q,u):return q.assign(val=u).pivot(index='adm',columns='rnd',values='val')[rs].dropna()
def wdist(q):
 p=wid(q,q.index)
 return pd.DataFrame({g:np.abs(xx.loc[p['R'+g[0]]].values-xx.loc[p['R'+g[1]]].values).sum(axis=1)/2 for g in gaps},index=p.index)
def seq(q):
 w=wid(q,xx.idxmax(axis=1));w['k']=np.select([(w.R1==w.R2)&(w.R1==w.R3),w.R2==w.R3,w.R1==w.R2,w.R1==w.R3],[0,1,2,3],4)
 return w.sort_values(['k','R1','R2'])
sw=seq(A);num={k:f'E{i+1:03}' for i,k in enumerate(list(sw.index)+[k for k in A.adm.unique() if k not in sw.index])}
t0=d[d.gap!='13'];ll=l.join(t0.adm,on='row',how='inner');same=ll[ll.duplicated(['adm','f'],keep=False)]
u=t0.copy();u[['tv','lead']]=same.groupby('row')[['tv','lead']].mean().reindex(u.index);u['nf']=same.groupby('row').size()
pick=u[u.adm.isin(u.groupby('adm')['switch'].nunique().loc[lambda s:s==2].index)].dropna(subset=['lead'])
paired=pick.pivot(index='adm',columns='switch',values='lead').dropna()
def diff(k):
 w=d.pivot(index='adm',columns='gap',values=k);return w['23']-w['12']
def src(key,x):
 x=pd.DataFrame(x).copy()
 if x.index.name=='adm':x.index=x.index.map(num)
 x.to_csv('src_'+key+'.tsv',sep='\t',index=True)
def out(k,x):
 x.to_csv('ext_'+k+'.tsv',sep='\t',index=False)
def cname(n):return re.sub(r'^([A-Z])[a-z]+ ',r'\1. ',str(n)).replace('_',' ')


pr,px,po,pi=get(B/'unifiedP.pkl');
z=np.load(J/'H12_first.npz',allow_pickle=True)
print(z.files)
y0=z['y'];print(len(y0),y0[:3],sum(pi.index.isin(y0)),po.shape)
q0=pi[['eligible']].copy();q0['H12']=pi.index.isin(y0)
assert q0.H12.sum()==1618
first=pr.sort_values(['day','adm']).drop_duplicates('pat')
print('index',po.columns.isin(first.i).sum(),po.columns.isin(first.index).sum())
def counts(sub):
 ids=po.columns.intersection(sub.i)
 if not len(ids):ids=po.columns.intersection(sub.index)
 assert len(ids)==len(sub)
 return po.loc[:,ids].sum(axis=1)
q0['all107']=counts(pr);q0['first97']=counts(first)
for i,(_,sub) in enumerate(pr.groupby('src')):q0['source'+str(i+1)+'_n'+str(len(sub))]=counts(sub)
print(q0[q0.H12].min())
w=book.create_sheet('S31_FINAL')
w.append(['Protein_ID']+list(q0))
for rr in q0.itertuples(name=None):w.append(rr)
style(w,[26]*7)
book.save('Index.xlsx')
with zipfile.ZipFile('Tables.zip','w') as zp:
 for n in ['Index','Table1','V1','V2','V3','V4','V5']:zp.write(n+'.xlsx')
print(hashlib.sha256(open("Tables.zip","rb").read()).hexdigest())
