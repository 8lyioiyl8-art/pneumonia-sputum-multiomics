start('S21',403)
panel('a',9,13,'优势菌更替的时间');panel('b',172,13,'主要贡献菌改变的通路比例');panel('c',360,13,'菌种贡献分布的总变差距离')
key(168,33,'优势菌保持',S);key(250,33,'优势菌更替',P)
mid(418,33,'每行一名患者，按更替先后分组',6.8,D)
rows=defaultdict(list)
for r in vals('S36a_36_self'):rows[r['sequence']].append(r)
assert len(rows)==23
order=sorted(rows,key=lambda u:(min(q['gap'] for q in rows[u] if q['switch']),u))
mid(63,47,'R1–R2',6.55);mid(105,47,'R2–R3',6.55);mid(143,47,'通路数',6.55)
for j,k in enumerate(['lead','tv']):
 a=ax(177+j*177,55,142,286);a.set(xlim=(-.04,1.04),ylim=(23.6,-.6),yticks=[],xticks=np.arange(0,1.1,.25),xticklabels=['0','25','50','75','100'] if not j else ['0','0.25','0.50','0.75','1.00'],xlabel='通路比例 (%)' if not j else '平均总变差距离')
 a.spines['left'].set_visible(False);grid(a,'x')
 for i,u in enumerate(order):
  yy=i+(i>=13)
  sub=sorted(rows[u],key=lambda q:q['switch']);assert len(sub)==2
  if not j:
   y=55+(yy+.6)/24.2*286
   txt(14,y,'%02d'%(i+1),6.8,D)
   for rec in sub:
    rect(43+42*(rec['gap']==23),y-4.8,40,9.6,[S,P][rec['switch']])
   mid(143,y,str(sub[0]['nf']),6.75)
   assert sub[0]['nf']==sub[1]['nf']
  a.plot([q[k] for q in sub],[yy,yy],lw=1.15,color=G)
  for q in sub:a.scatter(q[k],yy,marker='D' if q['switch'] else 'o',s=23,fc=P if q['switch'] else S,ec='white',lw=.4,zorder=4)
 if not j:ax21=[a]
 else:ax21.append(a)
check(ax21)
rule(10,215.7,509,215.7)
txt(12,379,'前 13 人在 R1 至 R2 更替，后 10 人在 R2 至 R3 更替。每人仅比较同次住院三个时点均可归属菌种的通路。',6.95,D)
txt(12,392,'圆点和菱形分别表示优势菌保持及更替。连线连接同一患者的两项观测，序号仅用于本图。',6.95,D)
end()
start('T1',576)
tb=docx.Document('P23_R15.docx').tables[0]
txt(14,14,'表 1    研究对象的人口学特征及肺炎患者的临床特征',9.4,K,True)
rule(14,26,506,26,K,1.05)
y=36
for i,row in enumerate(tb.rows):
 labels=[c.text for c in row.cells]
 if i in (0,4):
  if i==4:rule(14,y-9,506,y-9,K,1)
  for j,(x,s0) in enumerate(zip([19,315,498],labels)):txt(x,y,s0,8,U,True,'left' if not j else 'right')
  rule(14,y+8,506,y+8,K,.58);y+=17
 elif len(set(labels))==1:
  rect(14,y-6.6,492,13.3,'#EAF1F2');txt(19,y,labels[0],7.65,'#135859',True);y+=14
 else:
  for j,(x,s0) in enumerate(zip([28,315,498],labels)):txt(x,y,s0,7.6,K,False,'left' if not j else 'right')
  y+=13.35 if i!=3 else 19
rule(14,y-5,506,y-5,K,1)
for i,txt0 in enumerate(['连续变量以中位数（第 25、第 75 百分位数）表示，分类变量以例数（百分比）表示。各项百分比以相应有效观察数为分母。','入院时临床表现按入院例次统计，其余按独立患者或参照者统计。同日实验室检查采用各指标首次与留痰同日的记录。','基础疾病数可判定者为 107 人。同一患者可合并多种基础疾病或使用多类抗菌药物。']):txt(14,y+9+11*i,txt0,6.85,D)
end()