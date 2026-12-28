start('03',540)
panel('a',9,12,'深咳痰中 556 条通路的检出率')
order=get('src_3order');chg=get('src_3b');ids=[r['0'] for r in chg]
assert len(order)==556
for i,(s,c) in enumerate(zip(['R1  (116 份)','R2  (114 份)','R3  (105 份)'],[T,P,O])):key(224+i*79,12,s,c)
a=ax(39,35,459,94)
for j,(s,c) in enumerate(zip(rs,[T,P,O])):
 x=np.arange(1,557);y=col(order,s)
 a.scatter(x,y,c=c,alpha=.7,s=4,lw=0)
last=-10;lev=0
for k in sorted(ids,key=lambda k:[r['id'] for r in order].index(k)):
 ix=[r['id'] for r in order].index(k)+1
 lev=1-lev if ix-last<8 else 0;last=ix
 a.scatter(ix,107+lev*7.6,s=19,marker='v',c=K,ec='white',lw=.35)
a.set(xlim=(0,557),ylim=(-2,120),yticks=[0,25,50,75,100],ylabel='检出率 (%)',xticks=[1,100,200,300,400,500,556]);grid(a)
mid(259,154,'按三时点平均检出率由高至低排列。三角标记 R3 较 R1 相对丰度升高且通过多重校正的通路。',6.85,D)
panel('b',9,174,'通路相对丰度及其纵向变化');panel('c',294,174,'同次住院 R1 与 R3 的检出情况')
for j,(tag,c) in enumerate(zip(['均检出','仅 R3','仅 R1','均未检出'],[U,T,O,H])):key(300+j*51,190,tag,c,6.7)
rect(9,185.5,278,11,'#d2edf0');txt(17,191,'代谢通路',6.65,K)
for j,k in enumerate(rs):mid(128.1+19.6*j,191,k,7.1,U,True)
mid(217.5,191,'R3 − R1 及 95% CI',6.4,K);txt(271,191,'q',7,K,False,'center',True)
for i in range(7):
 y=201+(i+.5)*117/7
 rect(15.5,y-8.08,272,16.16,['#fbf5ea','#fbf5ea','#eaf5f5','#eaf5f5','#f3f0f9','#eef2f8','#eef2f8'][i])
for n3 in [0,1,2]:
 x3=177.75+22*n3
 rule(x3,201,x3,318,'#b0bdc7' if not n3 else '#e3e9ed',.55,'--' if n3==0 else '-')
 mid(x3,325,str(n3),6.3,D)
clr3=['#a66c20']*2+['#197981']*2+['#7150a1']+['#485e88']*2
def circ(x,y,rad,clr):
 fig.add_artist(Ellipse((x/520,1-y/h),2*rad/520,2*rad/h,fc=clr,ec='white',lw=.42,transform=fig.transFigure,zorder=2.9))

av3={(q['id'],q['round']):float(q['average'])*1e6 for q in get('src_3a')}
sc3=cm.from_list('seq',['#fff5dc','#f8d092','#ed935e','#ca4a58','#883561','#4c3368','#22274b'])
det={r['id']:r for r in get('src_3c') if r['type']=='det'}
for i,q in enumerate(chg):
 y=201+(i+.5)*117/7
 txt(9,y,str(i+1),6.5,D,False,'center');txt(17,y,q['1'],6.6)
 for j,k in enumerate(rs):
  u=av3[q['0'],k];level=np.sqrt(u/100)
  assert 0<=level<=1
  rect(118.5+j*19.6,y-8.1,19.18,16.2,sc3(level))
  mid(128.1+j*19.6,y,'%.1f'%u if u>=1 else '%.2f'%u,6.15,'white' if level>.42 else K)
 pt,low,up=[177.75+22*float(q[k]) for k in '234']
 rule(178.3,y,228,y,'#cbd7dc',.51)
 rule(low,y,up,y,clr3[i],1.15)
 circ(pt,y,2.85,clr3[i])
 qq=float(q['5'])
 radq=5*np.sqrt(np.log10(.05/qq))
 mid(241,y,'%+.2f'%float(q['2']),6.35,clr3[i],True)
 circ(259,y,radq,'#276d81')
 mid(276,y,q['5'],6.45,K,True)
 x=300
 for tag,c in zip(['both','gain','loss','none'],[U,T,O,H]):
  n=int(det[q['0']][tag]);w=n*2
  rect(x,y-6.2,w-.35,12.4,c)
  if n>=3:mid(x+w/2,y,str(n),5.65 if n==3 else 6.1,'white' if c in [U,T] else K)
  x+=w
 assert x==504
txt(8,325,'平均相对丰度（×10⁻⁶）',6.2,D)
for ii in range(128):rect(83+ii*.67,321.8,.73,4.2,sc3(ii/127))
for u in [0,1,10,50,100]:mid(83+85.76*np.sqrt(u/100),330,str(u),5.65,D)
mid(240,325,'调整差',6.1,D)
mid(271,325,'圆越大 q 越小',5.7,D)
for ii in [2,4,5]:
 y=201+ii*117/7;rule(8,y,284,y,'#d5dfe2',.45);rule(118.4,y,177.5,y,'white',1.6)
for yy,ss,clr in [(201,2,'#c28c44'),(234.43,2,'#227d82'),(267.86,1,'#735fa4'),(284.57,2,'#526992')]:rect(13.6,yy+1,1.6,ss*117/7-2,clr)
for ii,(tag,clr) in enumerate(zip(['碳源利用','一碳代谢','氨基酸','辅因子'],['#c28c44','#227d82','#735fa4','#526992'])):key(126+41*ii,174,tag,clr,6.3)
mid(400,325,'每行 102 对深咳痰，来自 92 人',6.7,D)
txt(10,339,'第 6、7 条通路的 24 对新增检出均来自同一文库来源。前后均检出的 22 对中，丰度差分别为 0.141 和 0.152 个 log₂ 单位。',6.6,D)
rule(10,349,510,349)
panel('d',9,363,'同日检出率与通路丰度的纵向变化')
key(313,363,'深咳痰',T);key(361,363,'咽拭子',O)
txt(410,363,'◆  变化差及 95% CI',6.8,U)
dd=get('src_3d');di=get('src_3di')
xd0=130;dx3=54
for j,k in enumerate(ids):
 x3=xd0+dx3*j
 mid(x3,380,str(j+1),7.2,clr3[j],True)
 mid(x3 if j else x3-11,390,k if j else 'GALACT-GLUCUROCAT-PWY',6.2,D)
 rule(x3-25,374,x3+25,374,clr3[j],1.4)
 if j:rule(x3-27,397,x3-27,518,'#e0e8ec',.5)
sect(8,409,67,'同日检出率 (%)',6.85);txt(9,421,'192 对标本',6.7,D)
sect(8,470,67,'R3 较 R1 的变化差',6.85);txt(9,481,'咽部减深咳痰 (log₂)',6.65,D);txt(9,492,'52 人',6.7,D)
a=ax(103,397,378,48); aa=ax(103,457,378,53)
for zzz,yl,yt in [(a,(0,77),[0,30,60]),(aa,(-1.4,.6),[-1,-.5,0,.5])]:
 zzz.set(xlim=(-.5,6.5),xticks=[],ylim=yl,yticks=yt);zzz.tick_params(axis='y',length=0,labelsize=6.3);zzz.spines[['left','bottom']].set_visible(False);zzz.spines['left'].set_visible(True);zzz.spines['left'].set_color(G);zzz.tick_params(axis='y',length=2,color=G)
a.axhline(0,color=G,lw=.65)
aa.axhline(0,c=K,lw=.65,ls=(0,(3,2)))
for j,(q,r) in enumerate(zip(dd,di)):
 assert q['id']==ids[j]==r['id'] and int(q['n'])==192 and int(r['patients'])==52 and float(r['q'])>.05
 pair=[(int(q['both'])+int(q[k]))*100/192 for k in ['sputum','pharynx']]
 for off,c3,v3 in zip([-.173,.173],[T,O],pair):
  a.vlines(j+off,0,v3,color=c3,lw=1.45,alpha=.6);a.scatter(j+off,v3,c=c3,ec='white',lw=.4,s=32,zorder=3)
  a.text(j+off,v3+7,'%.1f'%v3,ha='center',va='bottom',size=6.15,color=K)
 be,bot,top=map(float,[r['beta'],r['lower'],r['upper']])
 aa.errorbar(j,be,yerr=[[be-bot],[top-be]],marker='D',ms=4.35,mfc='white',mec=U,mew=1.05,elinewidth=1.1,c=U,capsize=3.7)
 mid(130+54*j,514,('%+.2f'%be).replace('-','−'),6.65,U,True)
mid(260,530,'b 中调整差为 R3 减 R1 (log₂)，圆面积与 log₁₀(0.05/q) 成正比。d 中 7 条通路的部位差异均未通过多重检验校正。',6.8,D)
end()