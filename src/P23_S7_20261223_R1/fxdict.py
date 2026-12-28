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

from openpyxl import load_workbook
F=P/'02_RawData/_metadata'
from collections import Counter
def csv(n):return pd.read_csv(F/('P23_'+n+'_20261114_R1.csv'),dtype=str,keep_default_na=False)
L=lock()
A=pd.DataFrame([dict(adm=L['by'][i]['admission_id'],pat=L['by'][i]['patient_id'],rnd=L['rr'][L['by'][i]['analysis_round']],day=L['by'][i]['sample_time'][:10])for i in sorted(L['U'])])
def src(n):
 t=csv(n);return t[t.admission_id.isin(A.adm)].copy()
adm=src('admissions').sort_values('admission_time')
adm['pat']=adm.admission_id.map(A.set_index('adm').pat.to_dict())
cm=src('Comorbidities');dx=src('Diagnoses')
f=next(F.glob('*250*验收版*xlsx'))
assert sha(f)==csv('SourcesRules').iloc[0].source_sha256
wb=load_workbook(f,read_only=True,data_only=True)
assert sha(Path('out_A05terms.tsv.gz'))=='f0ed996ffe83d2e9c4cf0ba83defe3bf7c75d6398876288c798fbd408a336666'
terms=pd.read_csv('out_A05terms.tsv.gz',sep='\t',keep_default_na=False)
names=dict(enumerate(terms.comorbidity_text,2))
assert len(names)==250 and set(names.values())==set(cm.comorbidity_text)
cm['idx']=cm.comorbidity_text.map({v:k for k,v in names.items()})

from collections import defaultdict
def kv(x):
 return (str(x[0]).strip().lstrip('0'),pd.Timestamp(x[1]))
amap={(str(t.medical_record_id).strip().lstrip('0'),pd.Timestamp(t.admission_time)):t.admission_id for t in adm.itertuples()}
assert len(amap)==len(adm)==121
def workbook_rows(ws):
 for ix,r in enumerate(wb[ws].values,1):
  if ix<2 or not r[0] or not r[1]:continue
  code=amap.get(kv(r))
  if code:yield ix,code,r
rawcm=list(workbook_rows('基础疾病明细'))
rawdx=list(workbook_rows('诊断明细'))
def tidy(s):return str(s or '').strip().replace('\r','').replace(' ','')
def verify(rows,df,key,ix):
 a=Counter((ad,tidy(t[ix])) for i,ad,t in rows)
 b=Counter(zip(df.admission_id,df[key].map(tidy)))
 print(key,len(rows),len(df),sum((a-b).values()),sum((b-a).values()))
 return a==b
vcm=verify(rawcm,cm,'comorbidity_text',3);vdx=verify(rawdx,dx,'diagnosis_verbatim_zh',4)
print('zero set confirm',set(cm.admission_id)==set(ad for i,ad,r in rawcm))
assert set(cm.admission_id)==set(ad for i,ad,r in rawcm)
print('number of records',len(cm),len(dx))

import collections
groups=defaultdict(list);why={};system={}
_rules = json.loads(Path(os.environ["P23_PRIVATE_RULES"]).read_text(encoding="utf-8"))
for rec in _rules['groups']:








































































 org,name,ns=rec.split('|');system[name]=org
 for n in map(int,ns.split()):groups[n].append(name)
for rec in _rules['omissions']:








 des,ns=rec.split('|')
 for n in map(int,ns.split()):why[n]=des
assert set(groups).isdisjoint(why) and set(groups)|set(why)==set(names)
special={int(k):v for k,v in _rules['special'].items()}
# 病史口径，不根据当前疾病活动状态丢弃明确病史
for idx,cat,name in _rules['overrides']:
 del why[idx];groups[idx].append(name);system[name]=cat
focus=set(_rules['focus'])
def reason(n):
 if n in special:return special[n]
 if n in why:return why[n]
 if len(groups[n])>1:return '一条多病，分别编码'
 return '按病名归类，同次入院同类去重'
def label(n):
 if n in why:return '仅保留原词' if n in _rules['verbatim'] else '需核对'
 return '暂归并待核' if n in focus else ('拆分' if len(groups[n])>1 else '归并')
def uniq(seq):return list(dict.fromkeys(seq))
def j(zz):return '、'.join(uniq(zz))

rx={'高血压':'高血压','糖尿病':'糖尿病','慢阻肺':'慢性阻塞性肺|慢阻肺','支气管扩张':'支气管扩张','哮喘':'哮喘','房颤':'心房[颤纤]|房颤','冠心病':'冠心病|冠状动脉粥样硬化性心脏病','心功能不全':'心功能不全|心力衰竭','慢性肾病':'慢性肾|慢性肾脏病','血脂异常':'血脂异常|高脂血症|高血脂','反流性食管炎':'反流性食[管道]炎','脑梗死':'陈旧.*脑梗|腔隙.*脑梗|脑梗.*后遗','恶性肿瘤相关':'癌|恶性肿瘤|淋巴瘤','慢性肝病':'肝硬化|慢性.*肝炎','骨质疏松':'骨质疏松','前列腺增生':'前列腺增生','帕金森':'帕金森','甲状腺疾病':'甲状腺功能减退|甲状腺功能亢进','免疫病':'类风湿|红斑狼疮|干燥综合征','痛风':'痛风','椎间盘突出':'椎间盘突出','慢性支气管炎':'慢性支气管炎'}
def flags(d):return j([c for c,pt in rx.items() if any(re.search(pt,z)for z in d)])

assert vcm and vdx and len(list(workbook_rows('患者主表')))==121
rx.update({'甲状腺病':'甲状腺炎|甲状腺多发结节','脑梗死相关':'脑梗','囊肿相关':'肝.*囊肿|肾.*囊肿','肺气肿或肺大泡':'肺气肿|肺大[泡疱]','脂肪肝':'脂肪肝'})
del rx['心功能不全'],rx['脑梗死']
firstids=set(adm.drop_duplicates('pat').admission_id)
firstr1=set(A[A.rnd=='R1'].sort_values(['day','adm']).drop_duplicates('pat').adm)
print('first count',len(firstids),len(firstr1))

def export(df,name):df.to_csv('fx_'+name+'.tsv',sep='\t',index=False)
initial={n:label(n) for n in names}
for rec in _rules['updated_groups']:










 org,name,ns=rec.split('|');system[name]=org
 for n in map(int,ns.split()):groups[n]=[name]
refine={int(k):v for k,v in _rules['refined'].items()}


sensitive=set(_rules['sensitive'])
def cause(i):
 if i in refine:return refine[i]
 if i in why:return '不单计。'+why[i]
 return reason(i)
export(pd.DataFrame([[n,names[n],int((cm.idx==n).sum()),initial[n],j(groups.get(n,[])) or '不单计',j(system[k]for k in groups.get(n,[])),cause(n),int(n in sensitive)] for n in names],columns='编号 原词 记录数 前次处理 本次病种 系统 依据 严格版去除'.split()),'H02_terms')
prev=pd.read_csv('history_per_admission_private.tsv',sep='\t',dtype=str,keep_default_na=False).set_index('admission_id')
# 诊断敏感性屏蔽不明确及急性表述，严格限定病种
rg={'高血压':'^高血压(病|[1-3ⅠⅡⅢ]|$)','糖尿病':'^(2型|Ⅱ型|II型|类固醇性)?糖尿病','慢性阻塞性肺疾病':'慢性阻塞性肺疾病|慢阻肺','支气管扩张':'^支气管扩张','支气管哮喘':'^支气管哮喘','血脂异常':'^高脂血症|^血脂异常','反流性食管炎':'^反流性食管炎','食管癌':'食管癌切除术后','肺癌':'肺.*癌.*术后|^肺鳞癌（cT','冠心病':'^冠心病|^冠状动脉粥样硬化性心脏病','慢性肾脏病':'^慢性肾(脏病|功能不全|小球肾炎)','帕金森病':'^帕金森病','脑梗死':'^陈旧性脑梗|^脑梗死后遗','骨质疏松':'^骨质疏松','前列腺增生':'^前列腺增生','桥本甲状腺炎':'^桥本氏?甲状腺炎','房颤':'^持续性心房颤动|^阵发性心房颤动'}
system.update({'食管癌':'肿瘤','桥本甲状腺炎':'内分泌及代谢'})
def build(ids):
 d=set(k for n in ids for k in groups.get(n,[]))
 for k,vs in [('脑血管病（未分型）',['脑梗死']),('心律失常（未分型）',['房颤','心房扑动']),('间质性肺疾病史',['肺间质病']),('胃食管反流病',['反流性食管炎']),('痴呆（未分型）',['阿尔茨海默病'])]:
  if d.intersection(vs):d.discard(k)
 return d
data={};check=[]
for t in adm.itertuples():
 a=t.admission_id;raw=cm.loc[cm.admission_id==a,'idx'].tolist();dd=build(raw)
 lines=dx.loc[(dx.admission_id==a)&(dx.diagnosis_stage=='admission'),'diagnosis_verbatim_zh']
 likely={k for k,expr in rg.items()if any(re.search(expr,x) and not re.search('可能|待查|临床考虑|待排|否认|疑似|[？?]',x) for x in lines)}
 if '转移性恶性肿瘤（原发未定）' in dd:likely.discard('肺癌')
 cat=prev.at[a,'review_key']
 ok=(not raw or bool(dd))
 tight=build(set(raw)-sensitive)
 data[a]=[dd if ok else None,dd|likely if ok or likely else None,tight if (not raw and not likely) or (ok and tight) else None]
 if cat:check.append([cat,prev.at[a,'originalterms'] or '无条目',j(sorted(dd)) or ('无法判定' if raw else '0'),j(sorted(likely-dd)) or '无新增',*[len(d)if d!=None else None for d in data[a]],int(a in firstids)])
cols=sorted(set.union(*(d for v in data.values()for d in v if d)))
export(pd.DataFrame(sorted(check),columns='复核号 原词编号 主定义 诊断补充提示 计数 诊断补充计数 严格计数 首次合格'.split()),'H02_review')
tables={};bt=[];ft=[];ct=[];co=[]
for i,name in enumerate(['main','dx','strict']):
 m=pd.DataFrame({a:[int(k in v[i]) if v[i]!=None else np.nan for k in cols] for a,v in data.items()},index=cols).T
 m['count']=m.sum(axis=1,min_count=1)
 m['systems']=[len(set(system[k]for k in v[i]))if v[i]!=None else np.nan for v in data.values()]
 tables[name]=m
 for cid,sel in [('all',set(adm.admission_id)),('first',firstids),('R1first',firstids&set(A.loc[A.rnd=='R1','adm'])),('firstR1',firstr1)]:
  mm=m.loc[sorted(sel)]
  for k in ['count','systems']:
   v=mm[k];bt.append([name,cid,k,len(v),v.isna().sum(),(v==0).sum(),(v==1).sum(),(v>=2).sum(),(v>=3).sum(),v.median(),v.max()])
  for k in cols:ft.append([name,cid,system[k],k,mm[k].count(),mm[k].sum(),mm.loc[mm[k]==1,'count'].ge(2).sum()])
  if name=='main'and cid=='first':
   b=mm[cols].dropna();x=b.T@b
   for u,k in enumerate(cols):
    for l in cols[u+1:]:
     if x.at[k,l]:co.append([k,l,x.at[k,l]])
   for a,z in mm.dropna().iterrows():ct.append([z['count'],z['systems']])
bt=pd.DataFrame(bt,columns='version set unit n unknown zero one multi three median max'.split());print(bt[bt.unit=='count'].to_string(index=False))
export(bt,'H02_burden');export(pd.DataFrame(ft,columns='version set system condition known yes multiple'.split()),'H02_frequency')
export(pd.DataFrame(co,columns=['condition1','condition2','n']).sort_values('n',ascending=False),'H02_coexist')
assert len(check)==16 and tables['main']['count'].isna().sum()==3
pickle.dump((tables,cols,firstids),open('fxh2_private.pkl','xb'))

