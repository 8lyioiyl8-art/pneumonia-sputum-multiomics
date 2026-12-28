start('01',510)
panel('a',9,12,'肺炎患者的连续观察');panel('b',305,12,'呼吸道微生物群多样性')
# study diagram
a=ax(10,26,280,99,True)
for x,c in [(29,T),(39,T)]:
 a.plot([34,34,x],[7,26,33],lw=2.2,color=c)
for sg in [-1,1]:
 tr=lambda x,y:(34+sg*x,y)
 a.add_patch(PathPatch(Path([tr(3,32),tr(9,12),tr(18,19),tr(25,46),tr(30,66),tr(21,60),tr(5,55),tr(1,52),tr(2,40),tr(3,32)],[1]+[4]*9),fc='#C6E3DF',ec=T,lw=.85))
 for s in [0,7,14]:
  a.plot([34+sg*(5+s*.39),34+sg*(13+s*.48)],[31+s,27+s*1.5],color=T,lw=.75)
 a.plot([34,34+sg*7,34+sg*13],[26,34,51],lw=1.3,color=T)
a.text(34,73,'110 名患者',ha='center',size=8.5,weight='bold')
a.text(34,86,'121 次住院',ha='center',size=7.4)
a.plot([85,265],[18,18],c=G,lw=.8)
for j,r in enumerate(rs):
 x=140+58*j;a.scatter(x,18,fc=U,ec='white',s=29,zorder=4);a.text(x,8,r,size=7.3,weight='bold',ha='center')
 for k,(val,c) in enumerate(zip([[118,115,107][j],[72,74,66][j]],[T,O])):
  y=37+21*k;a.barh(y,val*.345,left=x-20,height=12,fc=c);a.text(x-17,y,str(val),color='white',size=7,va='center',weight='bold')
for y,s in [(37,'深咳痰'),(58,'咽拭子')]:a.text(111,y,s,size=7,ha='right',va='center')
a.text(179,82,'340 份深咳痰  ·  宏基因组与同源代谢组',size=7.3,color=T,ha='center',weight='bold')
a.text(179,95,'另有 30 名健康参照者提供咽拭子',size=6.7,color=D,ha='center')
a=ax(331,38,169,78);grid(a)
for j,tag in enumerate(['src_1b0','src_1b1']):
 dd=get(tag);c=[T,O][j]
 vv=a.violinplot([col([q for q in dd if q['round']==r],'H') for r in rs],positions=np.arange(3)+(-.18 if j==0 else .18),widths=.34,showextrema=False,showmedians=True)
 for body in vv['bodies']:body.set_facecolor(c);body.set_alpha(.74);body.set_edgecolor(c);body.set_linewidth(.5)
 vv['cmedians'].set_color(K)
 for ir,r in enumerate(rs):
  u=col([q for q in dd if q['round']==r],'H');med=np.median(u)
  assert len(u)==[[118,115,107],[72,74,66]][j][ir]
  assert abs(vv['cmedians'].get_segments()[ir][0,1]-med)<1e-7
  xx=ir+(-.18 if j==0 else .18)
  a.text(xx+[-.046,.046][j],7.05,'%.3f'%med,ha='center',va='center',size=6.45,color=['#087770','#ab491e'][j],weight='bold',zorder=6)
  qaNumbers.append(['1b',tag,r,'Shannon median',len(u),med,'',''])
a.set(xticks=range(3),xticklabels=rs,ylabel='Shannon 指数')
a.set_ylim(0,7.59)
key(339,26,'深咳痰',T);key(392,26,'咽拭子',O);rule(435,26,444,26,K,1.0);txt(447,26,'标注为中位数',6.55,D)
panel('c',9,150,'相邻时点的群落组成距离');panel('d',189,150,'菌种检出、平均相对丰度及居首频率')
a=ax(35,173,135,93)
strip(a,[col(get(t),k) for t in ['src_1c0','src_1c1'] for k in ['12','23']],[T,T,O,O],.56)
a.set(xticks=range(4),xticklabels=['前段','后段']*2,yticks=[0,.5,1],ylabel='Bray–Curtis 距离');grid(a)
mid(71,288,'深咳痰  98 次',6.7,T);mid(137,288,'咽部  64 次',6.7,'#B94D26')
for j,(tag,ttl,c,mx) in enumerate([('det','检出率',T,100),('rel','相对丰度',U,25),('top','居首率',P,30)]):
 x=286+74*j;mid(x+31,167,ttl+' (%)',6.7,K,True)
 dd=get('src_1d'+tag)
 for i,q in enumerate(dd):
  y=182+i*14.35
  if not j:txt(x-7,y,['A. baumannii','C. striatum','S. oralis','K. pneumoniae','P. polymyxa','R. mucilaginosa','S. mitis'][i],6.65,K,False,'right',True)
  for k,tt in enumerate(rs):
   u=x+k*21.1
   if not q[tt]:mid(u+10,y,'—',6.3,G);continue
   v0=float(q[tt]);val=min(1,v0/mx)
   rect(u,y-6.65,20.3,13.3,tuple((1-val)*np.array([.95,.97,.97])+val*np.array(mpl.colors.to_rgb(c))))
   mid(u+10.15,y,'100' if v0==100 else '%.1f'%v0,6.05,'white' if val>.69 else K)
 for k,s in enumerate(rs):mid(x+10+k*21.1,282,s,6.4,D)
panel('e',9,307,'深咳痰优势菌的演变过程（88 人，98 次住院）');panel('f',331,307,'咽部与深咳痰的变化方向')
r=get('src_1e')
cs={AB:T,CS:O,'Streptococcus oralis':B,'Klebsiella pneumoniae':P,'Rothia mucilaginosa':Y}
def typ(q):
 x,y,z0=[q[r1] for r1 in rs];return 0 if x==y==z0 else 1 if x==z0 else 2 if x==y or y==z0 else 3
a=ax(86,335,227,126,True)
a.set(xlim=(-.1,2.1),ylim=(119,-2))
for i,k in enumerate([0,1,2,3]):
 rr=[q for q in r if typ(q)==k];n=len(rr)
 begin=[0,65,80,110][i];mid(45,335+(begin+n*.5+2)*126/121,['持续占优  58','重回优势  8','单次更替  23','连续更替  9'][i],7.1,K,True)
 pos={}
 for j,t in enumerate(rs):
  def rank(sp):return list(cs).index(sp) if sp in cs else 5
  ordered=sorted(rr,key=lambda q:(rank(q[t]),q[t],q['R1'],q['R2'],q['R3']))
  for m,q in enumerate(ordered):
   c=cs.get(q[t],G);x=j;y=begin+m
   a.add_patch(Rectangle((x-.038,y),.076,1.02,fc=c,ec='none',zorder=5))
   if j:
    old,oc=pos[q['sequence']];ribbon(a,x-1+.038,old,old+1.02,x-.038,y,y+1.02,oc,.46 if k==0 else .6)
   pos[q['sequence']]=(y,c)
for j,t in enumerate(rs):mid(96+103*j,324,t,7,D,True)
for j,(tag,c) in enumerate(zip(['鲍曼不动杆菌','纹带棒状杆菌','口腔链球菌','肺炎克雷伯菌','黏液罗氏菌','其他菌种'],list(cs.values())+[G])):key(18+j%3*103,477+13*(j//3),tag,c,6.75)
a=ax(387,342,111,113);a.axvline(0,color=G,ls='--',lw=.65)
for j,(b1,b2) in enumerate([(2.383,-.424),(-.154,.823)]):
 a.plot([b1,b2],[j,j],color=G,lw=1.4);a.scatter([b1,b2],[j,j],s=30,c=[T,O],edgecolor='white',lw=.5,zorder=4)
 for bb in [b1,b2]:a.text(bb-.27 if bb<0 else bb,j+.15,'%+.2f'%bb,ha='center',va='center',size=6.2)
a.set(yticks=[0,1],yticklabels=['B. wexlerae','E. coli'],ylim=(1.45,-.45),xlim=(-1.13,2.9),xlabel='相对丰度变化 (log₂)');a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
for q in a.get_yticklabels():q.set_style('italic')
key(359,326,'深咳痰',T);key(421,326,'咽部',O)
mid(419,490,'上为 R3 对 R1，下为 R3 对 R2。',6.7,D)
end()