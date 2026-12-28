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
priv=[];issues=[];detail=[]
for ii,t in enumerate(adm.itertuples(),1):
 ad=t.admission_id
 rec=cm[cm.admission_id==ad]
 ids=rec.idx.tolist()
 dis=uniq([c for n in ids for c in groups.get(n,[])])
 syslist=uniq([system[c]for c in dis])
 dc=dx[dx.admission_id==ad]
 base=dc[dc.diagnosis_stage=='admission'].diagnosis_verbatim_zh
 later=dc[dc.diagnosis_stage!='admission'].diagnosis_verbatim_zh
 sig=flags([x for x in base if not re.search('可能|待查|临床考虑|待排|否认|疑似|[？?]',x)])
 allmentions=flags(base)
 endmentions=flags(later)
 state='无条目按0' if not ids else '仅药敏待核' if set(ids)=={212} else '仅待核词条' if not dis else '已有可编码疾病'
 burden='待定' if ids and not dis else str(min(len(dis),2))
 pending=j([str(n)for n in ids if label(n)in ['需核对','暂归并待核']])
 row=[ad,t.pat,ad in firstids,ad in firstr1,len(rec),state,burden,len(dis)if dis or not ids else None,j(dis),len(syslist)if dis or not ids else None,j(syslist),j(map(str,ids)),pending,sig,allmentions,endmentions]
 priv.append(row)
 for q in rec.itertuples():detail.append([ad,q.source_locator,q.comorbidity_text,q.idx,label(q.idx),j(groups.get(q.idx,[])),reason(q.idx)])
 if not dis:
  issues.append(['复核%02d'%(len(issues)+1),state,'是' if ad in firstids else '否','是' if ad in firstr1 else '否',burden,sig or '未命中',allmentions or '未命中',endmentions or '未命中'])
cols='admission_id patient first firstR1 rows state group count labels systems orgs originalterms review flags_in flags_any flags_end'.split()
ac=pd.DataFrame(priv,columns=cols)
assert len(ac)==121 and ac.patient.nunique()==110 and len(detail)==588
assert (ac.rows.eq(0)==ac.group.eq('0')).all()
tab=[];labels=sorted(system)
coh=[('全部纳入入院（次）',ac),('每人首次合格入院（人）',ac[ac['first']]),('每人首次有R1标本的入院（人）',ac[ac.firstR1])]
for title,t in coh:
 z=t[t.group=='0'];r=[title,len(t),len(z),int((z.flags_in!='').sum()),int((z.flags_any!='').sum()),int((t.group=='1').sum()),int((t.group=='2').sum()),int((t.group=='待定').sum())]
 assert r[1]==r[2]+sum(r[5:])
 tab.append(r);print('counts',r)
 print('unknown',t.loc[t.group=='待定','originalterms'].tolist())
print('review',len(issues),'distinct labels',len(labels))
freq=[]
for term in labels:
 vals=[sum(term in zz.split('、') for zz in t['labels'])for _,t in coh]
 freq.append([system[term],term,*vals])
print('labels',sorted(freq,key=lambda r:-r[3])[:12])
words=[[n,names[n],int((cm.idx==n).sum()),label(n),j(groups.get(n,[])),j([system[c]for c in groups.get(n,[])]),reason(n)]for n in names]
for k in ['rows','labels','review','originalterms']:assert k in ac
print('words',collections.Counter(row[3] for row in words))

from openpyxl import Workbook
from openpyxl.styles import Font,Alignment,PatternFill
from openpyxl.utils import get_column_letter
book=Workbook();book.remove(book.active)
def sheet(name,headers,rows,widths):
 ws=book.create_sheet(name);ws.freeze_panes='B2';ws.sheet_view.showGridLines=False
 for i,row in enumerate([headers]+rows,1):
  assert len(row)==len(widths)
  ws.append(row);ws.row_dimensions[i].height=32 if i==1 else min(170,max(35,max(18*(1+len(str(t))*1.95//(w-2))for t,w in zip(row,widths))))
  for c0 in ws[i]:
   c0.font=Font(name='微软雅黑',size=10,bold=i==1,color='FFFFFF' if i==1 else '163551')
   c0.fill=PatternFill('solid',fgColor='12425C' if i==1 else ('EAF4F4'if i%2==0 else 'F7FAFC'))
   c0.alignment=Alignment(wrap_text=True,vertical='center')
 for i,w in enumerate(widths,1):ws.column_dimensions[get_column_letter(i)].width=w
 ws.auto_filter.ref=ws.dimensions
sheet('阅读说明',['项目','本次病史编码核对｜P23 H02　2026年12月23日'],[
['范围','只整理病史和交叉核对来源。未重新拟合任何组学或临床关联模型。原始表及原分析文件保留。'],
['原表核验','按病案号和入院时间对照250例验收版。项目入院121次，病史588条、诊断4188条，逐次入院逐原词核对数量及重复次数。'],
['零值','按作者确认，原基础疾病明细无行记0。诊断文字另列，不回填病史。该0只代表病史表口径。临床无共病对照的资格须另外核对。'],
['有记录但无有效病名','单独标记待定，不能因文本清理后没有有效词条就并入零组。药敏不作疾病。'],
['记录类别','病种数是当前标准化建议，按同次入院的不同类别计数。含暂归并项，需核对项和仅保留原词项不自动加入计数。拆分、别名、并发症和疾病范围可在词典逐条批注。'],
['来源提示','对诊断文字使用关键词核对。入院初筛排除标有可能、待查、临床考虑、待排、否认、疑似或问号的整条。全部入院提示另含这些文字。均不用于确诊。未命中不代表临床无病。'],
['分母','首次合格入院按入院时间选取。首次有R1标本按首次登记第一轮的实采日期选取。次与人及不同组内人数不可混用。'],
['使用限制','本表供研究团队审阅。分类和诊断提示不用于临床诊断。去标识复核号仅用于在受控表内定位。词典保留病史原词，限团队内部使用。'],
['复核依据','原病历核验版SHA256 '+sha(f)],['执行','服务器作业 '+os.environ['SLURM_JOB_ID']+'。仅在受控目录保留入院与明细对应表。']
],[26,100])
sheet('人数与分母',['范围','总数','病史无条目按0','其中入院初筛命中','其中入院全提示命中','暂归1种','暂归≥2种','待定'],tab,[39,12,20,21,23,15,16,14])
sheet('零值与待定复核',['复核号','病史表状态','首次合格','首次有R1','病史分组','入院初筛关键词','全部入院提示含疑似','出院或死亡记录提示'],issues,[14,19,13,13,12,39,39,39])
sheet('原词逐项核对',['索引','原始词条','记录数','处置','建议疾病类别','系统','说明'],words,[11,45,11,19,34,24,46])
sheet('类别覆盖',['系统','暂归类别','全部入院次数','首次合格人数','首次有R1人数'],sorted(freq,key=lambda x:-x[3]),[25,45,18,20,20])
out=Path('H02_history_review.xlsx')
book.save(out)
w=load_workbook(out,read_only=True)
assert w.worksheets[3].max_row==251 and w.worksheets[2].max_row==len(issues)+1
ac['review_key']=''
ac.loc[ac.group.isin(['0','待定']),'review_key']=[r[0]for r in issues]
ac.to_csv('history_per_admission_private.tsv',sep='\t',index=False)
pd.DataFrame(detail,columns='admission_id locator original termid rule suggested comment'.split()).to_csv('history_detail_private.tsv',sep='\t',index=False)
print('verified',sha(out))
def pack(n,files):
 rows=[]
 with zipfile.ZipFile(n+'.zip','x',zipfile.ZIP_DEFLATED,compresslevel=2)as z:
  for f in sorted(files):
   h=sha(f);z.write(f,f.name)
   rows.append(f.name+'\t'+str(f.stat().st_size)+'\t'+h)
  z.writestr('sha256.tsv','file\tbytes\tsha256\n'+'\n'.join(rows)+'\n')
 with zipfile.ZipFile(n+'.zip')as z:assert z.testzip()is None
 with open(n+'.zip','rb') as f:print(n,len(rows),Path(f.name).stat().st_size,hashlib.file_digest(f,'sha256').hexdigest())

pack('h02proof',[out,Path(__file__),Path('h02verify.py'),Path('h02read.py')])

