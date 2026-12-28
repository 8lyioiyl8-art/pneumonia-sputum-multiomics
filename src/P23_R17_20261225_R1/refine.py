exec(open('rest.py').read().split("n5=src")[0])
q6=src('Qbase').replace('首次观察前用药','首次观察前医嘱').replace('仅用两端实测值仍通过校正的 10 项','两次筛查均通过校正的 10 项').split('def init6(choice):')[1].split('import hashlib')[0]
exec(('def init6(choice):'+q6).replace('start(choice,674)','start(choice,372)').replace(' for j,id0 in enumerate([',' for j,id0 in enumerate([').replace("'MN13130']","'MN13130'][:1]").replace('x=33+j*67','x=40+j*67').replace("key(43,30,'无该病',S);key(100,30,'有该病',P)","key(28,30,'无',S);key(71,30,'有',P)").replace("check(hh)","pass"))
init6('06')
for yy,s1,s2 in [(42,'按时点比较峰信号','4 / 47,708'),(98,'比较病程中的变化','0 / 35,058')]:
 txt(117,yy,s1,7.5,D);txt(117,yy+19,s2,11,U,True)
 rule(117,yy+32,278,yy+32)
txt(117,151,'通过校正的比较数 / 相应检验数',6.5,D)
for x,lab,val in [(92,'主模型 57 人 · HC3','−1.057   [−1.895, −0.220]'),(250,'住院内斜率 · 11 人','−2.527   [−9.480, 4.426]'),(425,'仅限实测后仍通过的 10 项中','5 项共享 MP10247')]:
 rule(x-66,324,x+66,324);mid(x,337,lab,7.15,K,True);mid(x,352,val,7.1,U,True)
end()
start('S17',184)
panel('a',9,12,'不同基础疾病分组的峰信号分布')
key(352,12,'无该病',S);key(427,12,'有该病',P)
aa=[]
for j,id0 in enumerate(['MP11073','MN3178','MN5530','MN13130']):
 x=40+j*125;a=ax(x,56,90,95);aa.append(a)
 dd=get('src_6a'+id0);data=[[float(q['x']) for q in dd if int(float(q['h']))==i] for i in [0,1]]
 strip(a,data,[S,P],.47);a.set(xticks=[0,1],xticklabels=list(map(len,data)));a.locator_params(axis='y',nbins=3)
 mid(x+45,30,id0,7,K,True)
 if j==0:a.set_ylabel('log₁₀ 峰信号')
 mid(x+45,43,['R1 · COPD','R3 · COPD','R3 · COPD','R3 · 反流性食管炎'][j],7)
check(aa);end()
start('S08',304)
panel('a',9,13,'代谢峰纵向比较的实测覆盖和批次校正前后差异')
key(342,13,'校正前',P);key(402,13,'校正后',T)
rr=readrows('../P23_QC46_20261225_R1/results/comparisons.tsv')
dat={q['ID']:q for q in readrows('../P23_QC46_20261225_R1/results/features.tsv')}
for j in [0,1]:
 x=8+j*255
 for xx,tag in zip([25,66,117,185],['峰号','时点','人 / 住院','调整差 (log₁₀)']):mid(x+xx,36,tag,6.9,D,True)
 a=ax(x+147,45,91,224);a.set(ylim=(13.5,-.5));a.axvline(0,c=G,ls='--');a.set_yticks([]);a.spines['left'].set_visible(False);a.locator_params(axis='x',nbins=4)
 for i,q in enumerate(rr[j*14:(j+1)*14]):
  y=53+16*i
  mid(x+25,y,q['id'],6.8,M if dat[q['id']]['upQC2']=='0' else K)
  mid(x+66,y,'R'+q['contrast'][1]+'−R'+q['contrast'][0],6.6,D)
  mid(x+117,y,q['people']+' / '+q['stays'],6.5,K)
  u,v0=float(q['betaB']),float(q['betaC'])
  a.plot([u,v0],[i,i],c=G,lw=.8);a.scatter([u],[i],s=12,marker='s',c=P);a.scatter([v0],[i],s=12,c=T)
mid(260,297,'实测覆盖要求该对标本两端均有信号。红字表示第二批 QC 的填补前正信号为 0/16。',6.8,D)
end()

