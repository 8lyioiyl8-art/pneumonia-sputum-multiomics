import os,sys,json,csv,pickle,hashlib,re,zipfile
from pathlib import Path
assert os.getenv("SLURM_JOB_ID")
sys.modules["numexpr"]=sys.modules["bottleneck"]=None
import numpy as np,pandas as pd,openpyxl
J=Path('../P23_S7_pool_20261223_R1')
D=Path(next(s.split('  ')[1] for s in (J/'inputs.sha256').read_text().splitlines() if 'pos_norm.tsv' in s)).parent
R=D.parents[2]
fn='metabolomics_merge_data_raw.xlsx'
files=[R/fn,R/'pubs'/fn,R/'pubs/sampleinfo.xlsx']
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def rd(f):return pd.read_csv(f,sep='\t',float_precision='round_trip',low_memory=False)
N=[D/('meta.data_'+mo+'_norm.tsv') for mo in ['pos','neg']]
pr=D/'process_metadata.xls'
nm= pd.concat([rd(f).set_index('ID') for f in N])
pp=rd(pr).set_index('ID')

import io,math
B=Path('../P23_S7_20261223_R1')
def readheader(f):
 with f.open(encoding='utf-8-sig') as g:
  row=g.readline().strip().split('\t')
  assert len(row)==len(set(row)),f
for f in [*N,pr]:readheader(f)
assert nm.index.is_unique and pp.index.is_unique and nm.columns.is_unique
assert nm.shape==(1645,373) and np.isfinite(nm).all().all() and nm.min().min()>0
qc=[i for i in nm if i.startswith('QC')]
cl=[i for i in nm if i not in qc]
assert len(qc)==30 and len(cl)==343
import statistics as stats
sv=pd.Series([stats.stdev(t)/stats.mean(t) for t in nm[qc].values.tolist()],index=nm.index)
pv=sv*math.sqrt(29/30)
a,v,ob,A=pickle.load(open(J/'pool.pkl','rb'))
m=rd(J/'out_M08.tsv.gz').set_index('id').loc[nm.index]
ids=rd(B/'POSM01.tsv').dropna(subset=['i']).set_index('i').sort_index()
assert len(ids)==340 and ids.name.is_unique and list(ids.index)==list(v.index) and list(ids.name)==rd(B/'NEGM01.tsv').dropna(subset=['i']).set_index('i').sort_index().name.tolist()
assert set(ids.name)<=set(cl)
assert np.allclose(m.qc,sv,atol=1e-9,rtol=1e-8) and np.allclose(m.core,ob.mean().loc[m.index],atol=1e-9,rtol=1e-8)
assert ((sv.le(.30)&ob.mean().loc[m.index].ge(.5))==m.ok).all()
print('shapes',nm.shape,pp.shape,'QC',len(qc),'clinical',len(cl))
out=[];per=pd.DataFrame(index=m.index);per['mode']=m['mode']
def comp(label,df,log=False):
 assert df.index.is_unique and df.columns.is_unique
 ii=nm.index.intersection(df.index);cc=nm.columns.intersection(df.columns)
 print(label,'rows',len(df),len(ii),'cols',len(cc),'missing',len(nm.columns.difference(cc)),'extra peaks',len(df.index.difference(ii)))
 if len(ii)==0 or len(cc)==0:return
 for group,cols in [('clinical',cc.intersection(cl)),('QC',cc.intersection(qc))]:
  if not len(cols):continue
  x=nm.loc[ii,cols].to_numpy(float)
  if log:x=np.asarray([[math.log10(k+int(log==2)) for k in row] for row in x.tolist()])
  y=df.loc[ii,cols].to_numpy(float)
  vals=[]
  for ix,xs,ys in zip(ii,x.tolist(),y.tolist()):
   assert all(map(math.isfinite,ys))
   ds=[abs(a-b) for a,b in zip(xs,ys)]
   rs=[d/max(abs(a),1e-30) for a,d in zip(xs,ds)]
   err=ds if log else rs
   vals.append((ix,max(err),[i for i,e in enumerate(err) if e>1e-9],ds.count(0),max(ds),max(rs)))
  per.loc[ii,label+'_'+group+'_maxerr']=[z[1] for z in vals]
  per.loc[ii,label+'_'+group+'_fail']=[len(z[2]) for z in vals]
  for mo,prefix in [('all',''),('POS','MP'),('NEG','MN')]:
   vs=[z for z in vals if z[0].startswith(prefix)]
   if not vs:continue
   row=[label,group,mo,len(vs),len(cols),len(vs)*len(cols),sum(z[3] for z in vs),sum(len(z[2]) for z in vs),max(z[4] for z in vs),max(z[5] for z in vs),sum(bool(z[2]) for z in vs),len(set(i for z in vs for i in z[2]))]
   out.append(row)
   if mo=='all':print(row)
assert len(pp)==1357 and set(pp.index)<=set(nm.index) and set(nm.columns)<=set(pp.columns)
assert list(ids.sample_id)==list(A.s) and ids.sample_id.is_unique and v.index.equals(A.index)
assert v.columns.equals(ob.columns) and v.index.equals(ob.index) and set(v.columns)==set(m.index)

comp('processX',pp,True)
comp('processX1',pp,2)
comp('P23',v.T.set_axis(ids.name,axis=1),True)

per['process_in']=per.index.isin(pp.index)
per['qc_sample']=sv;per['qc_population']=pv
per['clinical_rate']=ob.mean();per['P23ok']=m.ok;per['representative']=m.rep
per['pass_rsd']=sv.lt(.30)
per['pass_clinical']=per.clinical_rate.ge(.50)
for k,vv in [('ddof1_LT',sv.lt(.30)),('ddof1_LE',sv.le(.30)),('ddof0_LT',pv.lt(.30)),('ddof0_LE',pv.le(.30)),('P23ok',m.ok),('rep',m.rep)]:
 print(k,int(vv.sum()),'vs process only/this only',int((~vv&per.process_in).sum()),int((vv&~per.process_in).sum()))
print('boundary',int(sv.eq(.3).sum()),sv.sub(.30).abs().min())
print(per.groupby(['mode','process_in','pass_rsd','pass_clinical','P23ok','representative']).size().to_string())
print(per.groupby('mode')[['process_in','pass_rsd','pass_clinical','P23ok','representative']].sum().to_string())

assert sha(files[0])==sha(files[1])
def workbook(f):
 book=openpyxl.load_workbook(f,read_only=True,data_only=True)
 vals=[]
 for mo in ['POS','NEG']:
  it=book[mo].values;h=list(next(it));assert len(set(h))==len(h)
  x=pd.DataFrame(list(it),columns=h).set_index('ID');assert set(nm.columns)<=set(x.columns)
  vals.append(x)
 book.close()
 return pd.concat(vals)
raw=workbook(files[0])
comp('Excel',raw)
assert set(raw.index)==set(nm.index)
rsd=pd.to_numeric(raw.RSD).loc[nm.index]
per['Excel_RSD']=rsd
print('RSD vs sample, population',np.abs(rsd-sv).max(),np.abs(rsd-pv).max(),'range',rsd.min(),rsd.max(),'pass',rsd.lt(.3).sum(),'different',rsd.lt(.3).ne(per.process_in).sum())
print('IDs',pp.index.difference(nm.index).size,raw.index.difference(nm.index).size)
print('RSD mismatch subset',per.loc[per.pass_rsd!=per.process_in,['qc_sample','qc_population','Excel_RSD','process_in']].head(8).to_string())
print('raw examples RSD',rsd.iloc[:4].tolist())
print('EXCEL vs norm identical order?',raw.index.equals(nm.index),raw.columns.intersection(nm.columns).equals(nm.columns))
print('logtable ids and columns',pp.index.isin(nm.index).all(),nm.columns.isin(pp.columns).all())
print('rep not process',int((per.representative&~per.process_in).sum()))
inputs=[*N,*files,pr,J/'out_M08.tsv.gz',J/'pool.pkl',B/'POSM01.tsv',B/'NEGM01.tsv']
def dump():
 pd.DataFrame(out,columns='source group mode peaks columns cells exact outside_tol max_abs max_rel affected_peaks affected_cols'.split()).to_csv('cells.tsv',index=False,sep='\t')
 per.to_csv('features.tsv',sep='\t')
 Path('hashes.txt').write_text(''.join(sha(f)+'  '+str(f).split('/projects/P23/')[-1]+'\n' for f in inputs))
inputs+=[J/'P23_pool_M_R1.py',J/'inputs.sha256',B/'unifiedM.pkl']
frozen={Path(s.split('  ')[1]).name:s.split('  ')[0] for s in (J/'inputs.sha256').read_text().splitlines()}
for f in [*N,B/'POSM01.tsv',B/'NEGM01.tsv',B/'unifiedM.pkl']:assert sha(f)==frozen[f.name]
assert list(a.index)==list(m.index)
for mo,(sub,h,e) in pickle.load(open(B/'unifiedM.pkl','rb')).items():
 ix=sub.dropna(subset=['i']).set_index('i').sort_index()
 assert list(ix.sample_id)==list(A.s) and list(ix.name)==list(ids.name)
 oo=pd.concat([k[1] for k in e.values()],axis=1)
 assert (ob.loc[:,h.index].values==oo.loc[h.index,ids.name].T.values).all()
 assert set(sub.name)==set(cl)
assert per.pass_rsd.equals(per.process_in) and not sv.eq(.30).any() and rsd.lt(.30).equals(per.process_in)
per['n_detected']=ob.sum().astype(int)
per['key']=a['InChI Key'].where(a['InChI Key'].str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]',na=False),pd.Series(a.index,index=a.index))
per['score']=a['Total score']
per['keeper']=''
for k,g in per[per.P23ok].groupby('key'):
 winner=sorted(g.index,key=lambda i:(-int(per.at[i,'n_detected']),sv[i],-float(per.at[i,'score'])))[0]
 per.loc[g.index,'keeper']=winner
assert all((r.keeper==i)==r.representative for i,r in per.iterrows())
assert (per.representative==a.rep).all() and (per.P23ok==a.ok).all()
assert all(z[7]==0 for z in out if z[0]!='processX')
difrows=[]
for tag,ix in [('all',pp.index),('QC_det',per.index[per.P23ok]),('representatives',per.index[per.representative])]:
 for only in [False,True]:
  dif=[abs(x-y) for x,y,b in zip(pp.loc[ix,ids.name].values.ravel().tolist(),v.loc[:,ix].T.values.ravel().tolist(),ob.loc[:,ix].T.values.ravel().tolist()) if not only or b]
  dif.sort()
  difrows.append([tag,only,len(dif),stats.median(dif),dif[-1],*[sum(d>t for d in dif) for t in [1e-9,1e-6,1e-4,1e-3,1e-2,.1]]])
  print(tag,only,len(dif),stats.median(dif),dif[-1],*[sum(d>t for d in dif) for t in [1e-9,1e-6,1e-4,1e-3,1e-2,.1]])
per['status']=['QC相对标准差未通过' if not r.pass_rsd else '检出率低于50%' if not r.pass_clinical else '同一InChIKey另选代表峰' if not r.representative else '保留为代表峰' for _,r in per.iterrows()]
dump()
print('checked')

for mo,f in zip(['POS','NEG'],N):
 assert set(rd(f).ID)==set(per.index[per['mode']==mo])
assert all(z[6]==z[5] for z in out if z[0] in ('P23','Excel'))
assert per.groupby('mode')[['process_in','P23ok','representative']].sum().values.tolist()==[[687,670,669],[670,634,632]]
assert int((sv>0.3).sum())==288 and per.loc[per.process_in&~per.P23ok].shape[0]==53
assert sum(per.P23ok&~per.representative)==3
assert sum(per.representative&~per.process_in)==0
assert sum((z[5] for z in out if z[0]=='processX1' and z[2]=='all'))==506161
assert abs(rsd-sv).max()<1e-12
assert (len(A),A.pat.nunique(),A.adm.nunique())==(340,110,121)
for key,k in [('detection_excluded',per.process_in&~per.P23ok),('duplicates',per.P23ok&~per.representative),('qc_excluded',~per.process_in)]:
 per.loc[k,['mode','qc_sample','Excel_RSD','n_detected','clinical_rate','key','keeper','status']].to_csv(key+'.tsv',sep='\t')
with open('logdiff.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t')
 w.writerow('subset observed_only cells abs_median abs_max gt1e-9 gt1e-6 gt1e-4 gt1e-3 gt1e-2 gt0.1'.split());w.writerows(difrows)
with open('representatives_log.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t')
 w.writerow('id cell_count max_abs_diff gt1e-3 gt1e-2 observed_count observed_max_abs_diff observed_gt1e-3 observed_gt1e-2'.split())
 mx=[]
 for j in per.index[per.representative]:
  d=[abs(x-y) for x,y in zip(pp.loc[j,ids.name].values.tolist(),v[j].tolist())]
  r=[x for x,b in zip(d,ob[j].tolist()) if b]
  w.writerow([j]+[n for y in (d,r) for n in (len(y),max(y),sum(t>1e-3 for t in y),sum(t>1e-2 for t in y))])
  mx.append(max(d))
print('peak counts .001/.01',sum(t>1e-3 for t in mx),sum(t>1e-2 for t in mx))
s=next(z for z in difrows if z[0]=='representatives' and not z[1])
u=next(z for z in difrows if z[0]=='representatives' and z[1])
assert s[2]==442340 and s[-2]==7
report=f"""# P23 痰液代谢组 | 三项一致性核验

**2026-12-24　·　ASSAY91004　·　服务器作业 {os.environ['SLURM_JOB_ID']}**  
本报告仅核对定量矩阵、对数变换与质控筛选。原始文件、正式分析结果和稿件均保持原样。

**结论**　P23 使用的合并定量值与测序组修订版一致，QC 过滤得到完全相同的峰集合。测序组处理表与 P23 的对数公式相差一个加数，分别可由同一矩阵完整复现。两张对数表不宜直接互换。三项核验未发现要求重跑 P23 的输入或筛选错误。

## 1　合并定量矩阵

按峰 ID 和列名匹配，分别核对正、负离子模式。列顺序有差异，未按列序号直接对比。Report 和 pubs 下同名的 metabolomics_merge_data_raw.xlsx 指纹相同。工作簿与 meta.data_pos_norm.tsv、meta.data_neg_norm.tsv 的全部定量值在读为双精度数值后逐一相等。

|对象|峰数|列数|核对值数|不相等|
|---|---:|---:|---:|---:|
|痰液|1,645|343|564,235|0|
|混合 QC|1,645|30|49,350|0|
|合计|1,645|373|613,585|0|

正式分析输入清单中两份 norm 文件、两份标本映射和原始检出标记来源与现存文件 SHA-256 一致。P23 纵向队列的 340 份痰液均能在 343 份中按标识定位，正负离子模式映射一致。340 份来自 110 名患者的 121 次入院。临床纳入和质谱峰筛选分别计数。

## 2　对数转换

令 x 为上述共同定量矩阵的线性信号。所有 x 均为有限正数。比较对数值使用绝对差 10⁻⁹，比较线性值使用相对差 10⁻⁹，另列完全相等数。测序组表内的注释列不参与数值核验。

|核验对象与公式|比较值数|超过容差|最大绝对差|
|---|---:|---:|---:|
"""
for label,title in [('processX','测序组处理表与 log10(x)'),('processX1','测序组处理表与 log10(x+1)'),('P23','P23 实际输入与 log10(x)')]:
 z=[w for w in out if w[0]==label and w[2]=='all']
 report+=f'|{title}|{sum(r[5] for r in z):,}|{sum(r[7] for r in z):,}|{max(r[8] for r in z):.8g}|\n'
report+=f"""
测序组 process_metadata.xls 的 1,357 个峰覆盖 343 份痰液和 30 个 QC。表内数值可由 log10(x+1) 复现，加 1 是从文件数值反推的公式。P23_pool_M_R1.py 读取 norm 表后直接计算 log10(x)，pool.pkl 实际存储的 340 × 1,645 个数值均完全相等。以上两条路径均从线性信号出发。

在 P23 的 1,301 个代表峰中，两种变换的绝对差中位数为 {s[3]:.6g}，最大为 {s[4]:.6g}。{s[2]:,} 个值中，{s[-3]} 个差异超过 0.001，涉及 {sum(t>1e-3 for t in mx)} 个峰，{s[-2]} 个超过 0.01，涉及 {sum(t>1e-2 for t in mx)} 个峰。仅计原始检出值，{u[2]:,} 个值中有 {u[-2]} 个差异超过 0.01。信号越低，加 1 对对数值的影响越大。以上差异是数值比较，不能据此判断某项统计推断会否改变。

## 3　QC 过滤及后续筛选

对每个峰的 30 个线性 QC 信号，用样本标准差（分母 n−1）除以均值重算 RSD。与工作簿 RSD 列最大绝对差 {abs(rsd-sv).max():.3g}。无峰恰为 0.30，严格小于与小于等于在本数据中保留的峰完全相同。若使用总体标准差会额外保留 12 个峰。按 QC 过滤得到的 ID 集合与 process_metadata.xls 双向差集均为空。

|阶段|正离子|负离子|合计|该步去除|
|---|---:|---:|---:|---:|
|共同定量矩阵|829|816|1,645|—|
|QC RSD < 30%|670|687|1,357|288|
|另要求 340 份痰液中填补前检出率 ≥ 50%|634|670|1,304|53|
|按完整 InChIKey 选代表峰|632|669|1,301|3|

已将正式分析的检出标记与上游标记逐格核对。53 个峰未达到至少 170 份痰液检出的要求，正离子 36 个、负离子 17 个。具有相同完整 InChIKey 的峰，按检出率降序、QC RSD 升序、注释总分降序选取，缺少完整标识的按峰 ID 单列。重建的两个筛选标记与正式 M08 表逐峰相同。全部代表峰都在测序组处理表中。

## 核验范围与记录

校正前后效果和关键特征离子的校正表现待补交资料后再核对。本次未重估任何关联或差异，无稿件改动。

- cells.tsv 列出逐模式、逐类标本的单元格核对。processX、processX1 分别对应未加 1、加 1 的变换，Excel 为线性值，P23 为已用输入。
- features.tsv 为 1,645 个峰的逐峰记录。qc_excluded.tsv、detection_excluded.tsv、duplicates.tsv 分别列出三步筛除的峰。keeper 为入选的代表峰 ID。
- logdiff.tsv 为三个筛选范围内两种对数值的直接比较，observed_only 为是否只纳入填补前检出值。representatives_log.tsv 列出各代表峰的差异。
- hashes.txt 为输入指纹。随附服务器核验代码及运行环境说明。明细不列出患者或临床标本编号。
"""
Path('report.md').write_text(report,encoding='utf8')
Path('runtime.txt').write_text(f"Slurm {os.environ['SLURM_JOB_ID']}\nPython {sys.version}\npandas {pd.__version__}\nnumpy {np.__version__}\nopenpyxl {openpyxl.__version__}\n")
with zipfile.ZipFile('audit.zip','w',8) as zz:
 for k in ['report.md','cells.tsv','features.tsv','qc_excluded.tsv','detection_excluded.tsv','duplicates.tsv','logdiff.tsv','representatives_log.tsv','hashes.txt','runtime.txt',Path(__file__).name,'safe.sh']:zz.write(k)
with zipfile.ZipFile('audit.zip') as zz: assert zz.testzip() is None
print('success',sha(Path('audit.zip')),sha(Path('report.md')))

