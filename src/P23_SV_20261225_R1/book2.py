from pathlib import Path
import os,zipfile,csv,hashlib,re
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter as L
assert os.getenv('SLURM_JOB_ID')
os.umask(0o077)
w=Workbook();idx=w.active;idx.title='阅读索引'
def append(sh,row):
 sh.append(row)
def style(sh,widths,freeze='B2'):
 sh.freeze_panes=freeze
 sh.sheet_view.showGridLines=False
 sh.sheet_view.zoomScale=85
 sh.sheet_properties.pageSetUpPr.fitToPage=True;sh.page_setup.orientation="landscape";sh.page_setup.fitToWidth=1;sh.page_setup.fitToHeight=0
 sh.auto_filter.ref=sh.dimensions
 for i,width in enumerate(widths):sh.column_dimensions[L(i+1)].width=width
 for cell in sh[1]:
  cell.fill=PatternFill('solid',fgColor='15485A');cell.font=Font(name='Microsoft YaHei',size=10,color='FFFFFF',bold=True);cell.alignment=Alignment(wrap_text=True,vertical='center')
 sh.row_dimensions[1].height=36
idx.append(['序号','点击工作表名跳转','内容和判读提示','记录行','列数','制表符原表'])
desc={}
for t in """F01 纵向时点比较校正。planned为原范围，finite为仅有效，rows为全部行
F02 S27限定检验集合，先限有效拟合，再按原规则去重校正
F03 同一三方组合的三项均可估计数及同时通过数
A01 三时点优势菌、排名差距和自身对照资格
A02 模式计数，分别列全部、领先差距、首次住院、患者等权
A03 首位更替与总变差距离交叉表
A04 总量相近的全部首位更替。A为前端，B为后端
A05 所有菌对、指定菌对、五条通路和其他组合在不同条件下的重复情况
A06 每次剔除一名患者后重建更替及往返
A07 指定菌对逐通路可比分母、方向与条件交集
A08 每条通路和有向菌对的事件数和人数
A09 指定菌对214次事件与批次、临床记录的对应
A10 同次住院同通路往返，12和23分别列出
A11 指定菌对分患者汇总。returns 为往返数
A12 双向能否由不同患者提供，每方向能否至少两人
A13 S37k 的四组比值范围复算
A14 图4c 三次住院与 S37j 逐点核对
B01 贡献与丰度参照的偏差。signed为实际减参照
B02 同人低覆盖相对常规覆盖的偏差变化
B03 原群落、剔除优势菌后与丰度参照模型
B04 各时段可用通路数及两种距离
B05 通路样本与有效贡献者范围
B06 未检出和检出转换，逐时段计数
B07 功能分散与总量变化的通路固定效应模型
C01 各自和固定分母，距离模型及临床与质量调整
C02 住院均值、偏差和系数差。contrast 为均值减偏差
C03 只保留实测峰，逐对实测及完整峰集
C04 前段、后段和距离差，附时间与质量信息
C05 优势更替组与未更替组的共同组成距离范围
C07 首次、均值、患者内和系数之差。按候选组分别校正
C09 原始完整检验族。使用 full 和 corrected_hits
C10 E04_first 为历史矩阵，E04_final 为正式校正口径
C11 生化匹配及反应位置，使用 firstQ_final。反应行非独立配对
C12 固定观察逐项调整，medcount 对应临床加 shareCt
D04 筛查病例基线。ABX一项限执行表，未覆盖者查D22
D06 核心菌和近缘种的检出、排名及同文库支持
D07 16类用药时间判定，含无法确认先后的同日记录
D08 固定首末配对的药物模型
D09 用药组与对照组基线、其他用药及实测支持
D10 既有病史及用药检验族的校正结果核验
D11 不同部位的临床病原记录。时间为相对入院小时
D12 常规检验按部位、方法及首次住院汇总
D13 同一HC3方案的检验比较。原版复现另见D21
D14 同一住院重复测量覆盖，斜率为小样本探索估计
D15 送样批次与住院内病原报告分组，均为描述
D16 按批次或检验记录限制后的两段距离差模型
D17 病史状态与各规则可分类数量。main 为正文口径
D18 首日血浆蛋白的原始与两端实测交叉，原或实测 q＜0.05 的并集
D19 同日三项共同样本与批次调整，HC3
D20 同一住院相邻配对。不同来源为重复核对，勿合计
D21 复现 X04，原小样本修正与三项校正
D22 全200次住院医嘱名称映射，不能当作执行时间
D23 121次住院核对表，未记录直接纳入证据的项目保留待核
D24 同期临床检验相邻时段的可用范围
E01 输入版本、原始文件及交付清单匹配
E02 第八部分各检验族重算
E03 图6f 中心节点、数量及共同标本范围
E04 重跑与历史表逐字段比较，agree 包括两侧均不可估计
E05 分层更替及图6f关键字段比对
E06 共享节点与独立关系数
E07 R16文献和既有题录核验记录的匹配
E08 R9随稿工作簿页签目录
E09 原表S42e的七类关系组合
E10 R16随包原表摘录，S42a与最终网络范围不同
E11 更换校正范围前后按方向计数
E12 早期候选与正式网络组合
E13 图6f逐行核对正式网络，末四列为判定
E14 图1b中位数与人数
E15 图2b信号比与区间
E16 正式网络七类组合对照S42e
E17 图2b的来源与留一诊断
E_QC 代谢组历史核验逐项复现
E_audit 历史稳健性模型与符号检验
E_bands 不同阈值和计算单位
E_discordant 23人自身对照均差、区间与重抽样
E_mapping 生化对应237对及独立校正范围
E_review 分通路补充检验范围与敏感性
E_wild 历史扰动检验及方向一致数""".splitlines():
 k,v=t.split(' ',1);desc[k]=v
paths=[p for p in sorted(Path('res').glob('*.tsv')) if p.stem[:3] not in ['D01','D02','D03','D05','C06','C08']]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def cv(t):
 if t in ('True','False'):return t=='True'
 if re.fullmatch(r'-?(?:0|[1-9]\d{0,13})(?:\.\d+)?(?:e[+-]?\d+)?',t,re.I):
  return float(t) if '.' in t or 'e' in t.lower() else int(t)
 return t
with zipfile.ZipFile('fulltables.zip','w',zipfile.ZIP_DEFLATED) as zz:
 for ix,p in enumerate(paths,1):
  nm=p.stem[:31];desc0=next((v for k,v in desc.items()if nm.startswith(k)),None);assert desc0,nm
  sh=w.create_sheet(nm);sh.sheet_properties.tabColor={'A':'156165','B':'7A6391','C':'2B5E94','D':'AD672C','E':'68757C','F':'036955'}[nm[0]]
  zz.write(p,'Tables/'+p.name)
  with p.open(encoding='utf-8-sig',newline='')as f:
   reader=csv.reader(f,delimiter='\t');head=next(reader);sh.append(head);widths=[min(42,max(14,len(k)+3))for k in head]
   for j,t in enumerate(reader):
    assert len(t)==len(head),(p,j)
    sh.append([cv(x)for x in t])
    if j<90:widths=[max(ww,min(len(x)+3,43))for ww,x in zip(widths,t)]
  assert sh.max_row>1,p
  style(sh,widths)
  idx.append([ix,nm,desc0,sh.max_row-1,sh.max_column,p.name]);cl=idx.cell(ix+1,2);cl.hyperlink="#'"+nm+"'!A1";cl.style="Hyperlink"
  idx.cell(ix+1,3).alignment=Alignment(wrap_text=True,vertical='center');idx.row_dimensions[ix+1].height=32
  for cell in idx[ix+1]:
   if ix%2:cell.fill=PatternFill('solid',fgColor='EBF4F5')
 style(idx,[9,34,65,10,9,42])
 zz.writestr('SHA256.txt','\n'.join(sha(p)+'  Tables/'+p.name for p in paths))
 zz.writestr('目录.tsv','\ufeff'+'\n'.join('\t'.join(map(str,k)) for k in idx.values))
w.save('complete.xlsx')
wb=load_workbook('complete.xlsx',read_only=True)
print('SHEETS',len(paths),sum(sh.max_row-1 for sh in wb.worksheets[1:]),len(wb.sheetnames),flush=True)
assert len(wb.sheetnames)==len(paths)+1
for p in ['complete.xlsx','fulltables.zip']:assert zipfile.ZipFile(p).testzip()==None
