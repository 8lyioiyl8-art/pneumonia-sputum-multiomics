start('05',588)
panel('a',9,12,'同次住院内菌群组成、功能谱与实测代谢谱的变化幅度')
key(342,12,'正离子模式',T);key(412,12,'负离子模式',P)
r=vals('S38a_38_distance')
ef={(q['layer'],q['mode']):q for q in vals('S38b_E02check') if q['set']=='same_admission_difference'}
a5=[];above=[];side=[]
for i,(k,u,s) in enumerate([('bc','species','菌群组成     88 人 · 98 次住院'),('fc','function','功能谱     86 人 · 96 次住院')]):
 x=42+250*i;mid(x+88,33,s,8,K,True)
 a=ax(x,74,174,131);b=ax(x,45,174,24);c=ax(x+5+174,74,23,131);a5.append(a);above.append(b);side.append(c)
 for v0 in [b,c]:v0.axis('off')
 a.set(xlim=(-1,1),ylim=(-1.32,1.32),xticks=[-.8,-.4,0,.4,.8],yticks=[-1,-.5,0,.5,1],xlabel=('菌群组成' if i==0 else '功能谱')+'距离差',ylabel='实测代谢谱距离差')
 a.fill_between([-1,0],-1.32,0,color='#F0F4F3');a.fill_between([0,1],0,1.32,color='#F0F4F3');zero(a)
 for j,(mode,color) in enumerate([('POS',T),('NEG',P)]):
  xx,yy=np.array([(q[k],q[mode]) for q in r if q[k] is not None]).T
  R=ef[u,mode];assert len(xx)==R['n']
  a.scatter(xx,yy,c=color,s=10,marker='o' if not j else '^',alpha=.64,lw=.22,ec='white')
  if j==0:b.hist(xx,bins=np.linspace(-1,1,34),color='#92A8B1',ec='white',lw=.25)
  c.hist(yy,bins=np.linspace(-1.32,1.32,32),color=color,histtype='stepfilled',orientation='horizontal',alpha=.54)
  txt(x+1,238+j*11,'●' if not j else '▲',7,color,True)
  txt(x+12,238+j*11,'β  %.3f    [%.3f, %.3f]'%(R['beta'],R['lower'],R['upper']),7.2,color,True)
  txt(x+118,238+j*11,'同段变化更大  %s/%s'%([[64,62],[59,62]][i][j],R['n']),6.5,D)
 b.set_xlim(-1,1);c.set_ylim(-1.32,1.32)
for sub in [a5,above,side]:check(sub)
mid(260,265,'横纵轴均为 R2–R3 距离减 R1–R2 距离。阴影表示两者在同一时段变化较大。每种模式下每点一次住院，方括号为 95% CI。',6.9,D)
panel('b',9,287,'菌种贡献分布与代谢谱');panel('c',211,287,'同次住院内的菌种丰度与代谢峰信号')
a=ax(56,310,129,85);a.axvline(0,ls='--',color=G,lw=.7)
et={(q['family'],q['y']):q for q in vals('S37c_audit') if q['test']=='primary' and q['family'] in ['contrib','extra']}
for i,kind in enumerate(['contrib','extra']):
 for j,mode in enumerate(['POS','NEG']):
  q=et[kind,mode];ci(a,i+j*.27,q['beta'],q['lo'],q['hi'],[T,P][j],['o','^'][j])
a.set(ylim=(1.62,-.38),yticks=[.135,1.135],yticklabels=['基础模型','联合模型'],xticks=[-.5,0,.5,1],xlabel='调整斜率及 95% CI');a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
cm1=cm.from_list('m',['#D2E5E8','#55A8B4','#175076','#172540'])
axes=[]
for j,(lab,ph,sl) in enumerate(zip(['S. infantis','B. wexlerae','C. striatum'],['MP11509','MN12688','MP7226'],['−0.219','−0.218','+0.078'])):
 r=get('src_5c'+ph);u=230+j*96
 a=ax(u,316,75,73);axes.append(a);zero(a)
 a.hexbin(col(r,'x'),col(r,'y0'),gridsize=14,mincnt=1,cmap=cm1,bins='log',lw=.14,ec='white')
 txt(u+37,304,lab,7.1,K,False,'center',True);mid(u+37,410,ph+'    β = '+sl,6.5,D)
 a.locator_params(axis='x',nbins=3);a.locator_params(axis='y',nbins=3)
check(axes)
mid(366,422,'横轴为菌种丰度偏差，纵轴为峰信号偏差，深色表示密度较高。',6.4,D)
panel('d',9,440,'甲硫氨酸候选峰 MP3461 与菌种及通路的首次同期关联')
txt(298,440,'斜率  [95% CI]',6.9,D)
rule(378,440,394,440,B,1.5);txt(398,440,'正关联',6.8);rule(444,440,460,440,M,1.5,'--');txt(464,440,'负关联',6.8)
tt=[q for q in vals('S27b_tripleReview') if q['subset']=='joint' and q['mode']=='first']
assert len(tt)==9 and all(q['q_local']<.05 and q['id']=='MP3461' for q in tt)
db={(q['species'],q['f'],q['pair']):q for q in tt}
assert db[AB,'PWY-702','XM']['beta']==db[AB,'PWY-I9','XM']['beta']
assert all(q['patients']==(107 if q['species']==AB else 81) for q in tt)
ss='Streptococcus sanguinis';ff1='PWY-702';ff2='PWY-I9'
sp5=[(ss,ff1),(AB,ff1),(AB,ff2)]
a=ax(0,449,520,116,True)
def line5(x,y,u,w,val):
 c=normcolor(val)
 pts=[(x,y),(x+(u-x)*.50,y),(u-(u-x)*.50,w),(u,w)]
 a.add_patch(PathPatch(Path(pts,[1,4,4,4]),fc='none',ec=c,lw=1.45,ls='-' if val>0 else (0,(3,1.45)),capstyle='round'))
def link5(x1,x2,y5,q):
 b=q['beta'];c5=normcolor(b)
 a.plot([x1,x2],[y5,y5],color=c5,lw=1.45,ls='-' if b>0 else (0,(3,1.45)),solid_capstyle='round')
 u=(x1+x2)*.5
 a.text(u-11,y5-6,fmt(b),size=7.45,ha='right',va='center',color=c5,weight='bold')
 a.text(u-7,y5-6,'[%.3f, %.3f]'%(q['lower'],q['upper']),size=6.3,ha='left',va='center',color=D)
def node5(x,y,tag):
 c,shape={'s':(T,'o'),'p':(P,'s'),'m':('#c3872e','D')}[tag]
 a.scatter(x,y,marker=shape,s=56,ec='white',lw=.65,fc=c,zorder=6)
for i,(name5,sp,nn,xx5,branches,base5) in enumerate([('S. sanguinis',ss,81,21,[(ff1,13)],33.5),('A. baumannii',AB,107,79,[(ff1,57),(ff2,79)],101)]):
 a.text(44,xx5-4.5,name5,size=7.75,style='italic',color=K,ha='center',va='center')
 a.text(44,xx5+6.6,str(nn)+' 人',size=6.65,color=D,ha='center',va='center')
 a.text(480,xx5-4.5,'MP3461',size=8.1,color=K,weight='bold',ha='center',va='center')
 a.text(480,xx5+6.6,'甲硫氨酸候选峰',size=6.4,color=D,ha='center',va='center')
 for func,y5 in branches:
  left=db[sp,func,'XF'];right=db[sp,func,'FM']
  line5(82,xx5,117,y5,left['beta']);link5(117,233,y5,left)
  line5(403,y5,438,xx5,right['beta']);link5(287,403,y5,right)
  a.add_patch(FancyBboxPatch((232,y5-6.4),56,12.8,boxstyle='round,pad=.05,rounding_size=3',fc='#f0edf8',ec=P,lw=.72,zorder=4))
  a.text(260,y5,func,size=7.25,color='#644489',weight='bold',ha='center',va='center',zorder=5)
 xm=db[sp,ff1,'XM']
 line5(82,xx5,133,base5,xm['beta']);link5(133,387,base5,xm);line5(387,base5,438,xx5,xm['beta'])
 node5(82,xx5,'s');node5(438,xx5,'m')
a.plot([9,510],[41,41],c=L,lw=.55)
mid(260,561,'PWY-702   L-甲硫氨酸生物合成Ⅱ                    PWY-I9   由 L-甲硫氨酸合成 L-半胱氨酸',6.7,D)
mid(260,572,'每条线表示两项测量之间的关联。各组最下方的连线表示菌种与 MP3461 的关联，路径排列不表示中介作用。',6.65,D)
mid(260,582,'患者内纵向分析中，2,293 个可估计的组合均未出现三项关联同时通过多重校正的情况。',6.65,D)
end()