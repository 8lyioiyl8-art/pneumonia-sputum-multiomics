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

from zipfile import ZipFile,ZIP_DEFLATED
import gzip
name='P23_S7_Evidence_20261223_R3.zip'
ref=pd.read_csv(B/'rr_audit_checked.tsv',sep='\t')
assert len(ref)==65
z=np.load('E04_first.npz');q=np.load('finalQ.npz')['q']
assert (q<=.05).sum()==17999
np.savez('E04_first_final.npz',**{k:(q if k=='q' else z[k])for k in z.files})
items=sorted([i for i in Path('.').glob('out_*.tsv.gz') if i.name.split('.')[0] not in ['out_allhits','out_allmodels','out_H13','out_H14','out_H14nodes','out_H15','out_H15counts']])
other=['B01','B02','B03','B04','B05','B06_C05','B08','C07','C08','C08healthy','C08throat','D04','D06','D06mixed','D06levels','A02','A03','H06','H07audit','H07reconcile']
prior=[B/('out_'+k+'.tsv.gz') for k in other]+[B/('rr_'+k+'.tsv') for k in ['D07','E01_features','E01_links','E01_51','H02','H05','network','H15','H13_summary','labmain','labulous','H10a','severity','timing','order','checked36','screen']]+[B/'out_functions.tsv']
prior+=[B/('fx_'+k+'.tsv')for k in ['H02_effect','H05_effect','H02_groups','H05_time','H02_community'] if (B/('fx_'+k+'.tsv')).exists()]
refm=[]
with ZipFile(name,'x',ZIP_DEFLATED,compresslevel=2)as f:
 for i in items+prior:
  hd=gzip.open(i,'rb').readline() if i.suffix=='.gz' else i.open('rb').readline()
  if set(hd.decode().strip().split('\t'))&{'pat','adm','patient_id','sample_id','admission_id','sample_date','detection_id'}:
   print('skip private',i.name);continue
  key=('current/'if i in items else 'retained/')+i.name
  f.write(i,key);refm.append([key,i.stat().st_size,sha(i)])
 for i in list(Path('.').glob('direction*.npz'))+[Path('obsH12.npz'),Path('E04_first_final.npz')]:
  f.write(i,'matrix/'+i.name);refm.append(['matrix/'+i.name,i.stat().st_size,sha(i)])
 save(pd.DataFrame(refm,columns=['file','size','sha256']),'evidence')
 f.write('evidence.tsv')
 f.writestr('说明.txt','''P23 第七部分全项审核 R3
current 为当前合并表分析，retained 为沿用的独立结果。tsv.gz 解压后为 UTF-8 制表分隔文件。大表建议用统计软件读取。
out_tests 以 full、estimated、corrected_hits 和 qmin 为准。out_selection 是通过初筛的行，最终需用 q≤0.05。E04 首次模型的 49 个不可估通路在最终校正中保留，matrix/E04_first_final.npz 替代首轮矩阵同名条目。其余完整结果见全模型压缩包。
out_checked 为校正和敏感性复核，out_edges、out_nodes、out_overlap 为本轮候选边、节点、共同观察。overlap 的 match1 和 match2 中 0 表示未达到要求，1 表示方向不一致，2 表示方向一致。both 取两项的较低值。参与者数、同次入院数、同一标本数和双端实测数分别为 people、admissions、same_sample、all_observed。没有实际重估时 eligible 为0。历史网络只用于核查原定义。
out_E05 中 XF、XM、FM 依次是物种与功能、物种与分子、功能与分子。先限 eligible，再看 q_local。out_E06joint 和 direction 按真实观测记录升降。矩阵中 up/down 为共同升降，opposite 方向相反，tie 有零差。obsH12 中 n_beta_se_df_p 依次为人数、估计、标准误、自由度、P值。H12review 中 restricted_q 是仅双端实测复核的全表校正。
out_H03levels、out_H05levels 按 task、type、kind、tier 分层。主结果看 primary 的 adjusted_beta、adjusted_q。prior_primary 是起点已有，new_primary 是区间新增，explore 另列。out_H09 记录 lab、统计层次、效应及仅实测复核。out_review 为纵向峰估计与轨迹。H13 原始调整项及各单项复核见 out_checked。统计单位及比较问题见审核本。''')
with ZipFile(name)as f:assert f.testzip() is None
print('END evidence',len(refm),sha(Path(name)),Path(name).stat().st_size)
