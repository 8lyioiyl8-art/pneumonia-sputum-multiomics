start('06',674)
panel('a',9,12,'基础疾病与深咳痰代谢峰');panel('b',299,12,'首次观察前用药与峰信号变化')
key(43,30,'无该病',S);key(100,30,'有该病',P)
hh=[]
for j,id0 in enumerate(['MP11073','MN3178','MN5530','MN13130']):
 x=33+j*67;a=ax(x,55,49,78);hh.append(a)
 dd=get('src_6a'+id0);data=[[float(q['x']) for q in dd if int(float(q['h']))==i] for i in [0,1]]
 strip(a,data,[S,P],.47);a.set(xticks=[0,1],xticklabels=list(map(len,data)));a.locator_params(axis='y',nbins=3)
 mid(x+24,44,id0,7,K,True)
 if j==0:a.set_ylabel('log₁₀ 峰信号')
 mid(x+24,154,['R1 · COPD','R3 · COPD','R3 · COPD','R3 · 反流性食管炎'][j],6.3)
check(hh)
a=ax(353,49,140,84);a.axvline(0,color=G,ls='--')
for j,(raw,b,l,u) in enumerate([(-.212,-1.117,-1.555,-.678),(-.112,.193,.103,.284)]):
 a.scatter([raw],[j-.15],s=17,ec=K,fc='white',lw=.7)
 ci(a,j+.15,b,l,u,[U,M][j])
a.set(yticks=[0,1],yticklabels=['MN5608','MN9894'],xticks=[-1.5,-1,-.5,0,.5],xlim=(-1.75,.55),ylim=(1.52,-.52));a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
txt(329,31,'○   未调整       ●   调整后与 95% CI',6.8,D)
mid(414,153,'R3 与 R1 的变化差 (log₁₀)',7)
mid(413,164,'上为头孢菌素类复方，下为青霉素类复方',6.35,D)
panel('c',9,179,'首次同日测量');panel('d',167,179,'患者内重复测量');panel('e',321,179,'首日代谢峰与血浆蛋白')
dd=get('src_6c0');a=ax(37,206,111,87);a.scatter(col(dd,'h'),col(dd,'x'),s=13,c=T,alpha=.68,lw=.3,ec='white');grid(a)
a.set(xlabel='Shannon 指数',ylabel='白细胞计数 (10⁹/L)');a.locator_params(nbins=4)
mid(92,194,'58 人的同日观察',6.6,D)
dd=get('src_6d');a=ax(195,206,107,87);zero(a)
for i,gr in enumerate(sorted(set(q['group'] for q in dd))):
 rs6=sorted([q for q in dd if q['group']==gr],key=lambda q:float(q['h']))
 a.plot(col(rs6,'h'),col(rs6,'x'),color=[T,P,O,B,G][i%5],lw=.95,marker='o',ms=3.7,mec='white',mew=.33)
a.set(xlabel='Shannon 指数偏差',ylabel='白细胞计数偏差 (10⁹/L)');a.locator_params(nbins=3)
mid(249,194,'11 人，23 次同日测量',6.6,D)
protein=sorted(vals('S32a_H12review'),key=lambda q:q['beta'])
a=ax(352,206,147,87);a.axhline(0,lw=.5,c=D)
for j,q in enumerate(protein):
 c=normcolor(q['beta']);a.vlines(j,0,q['beta'],color=c,lw=1.5);a.scatter(j,q['beta'],s=17,fc=c if q['restricted_q']<.05 else 'white',ec=c,lw=.8,zorder=3)
a.set(xticks=[],ylabel='关联斜率');a.locator_params(axis='y',nbins=4)
mid(425,194,'18 项关联，按斜率排序',6.6,D);mid(425,307,'●   仅用两端实测值仍通过校正的 10 项',6.5,D)
panel('f',9,332,'共同标本中的两两关联')
fd=get('S42d');ff=get('S42f')
g1=[q for q in fd if q['layer']=='first'];gw=[q for q in fd if q['layer']=='within']
assert (len(g1),len(ff),len(gw))==(34,34,67)
assert all(q['both']=='2' for q in fd+ff)
def sortrows(r):return sorted(r,key=lambda q:(q['node']!='peak:MP8544',q['node'],float(q['beta1'])))
g1=sortrows(g1);ff=sortrows(ff)
gw0=[sorted([q for q in gw if q['name_x1orig']==sp],key=lambda q:float(q['beta1'])) for sp in ['Blautia wexlerae','Corynebacterium striatum','Streptococcus infantis']]
assert list(map(len,gw0))==[38,21,8]
heat=cm.from_list('bipolar',['#861e47','#d34362','#f09585','#fff8f0','#8fcbdd','#337cb4','#193f72'],512)
def shade(b):
 b=float(b);assert abs(b)<=.8
 return heat(.5+.5*np.sign(b)*np.sqrt(abs(b)/.8))
rect(121,328,4.5,6.6,'#394d60');txt(128,331,'三项均实测',6.55,D)
rect(172,328,4.5,6.6,'#c9d4db');txt(179,331,'未全部实测',6.55,D)
txt(237,331,'关联斜率 β',7,K,True);txt(284,331,'负关联',6.75,M,True);txt(463,331,'正关联',6.75,B,True)
for i in range(180):rect(313+.78*i,328,.84,5.2,heat(i/179))
for v6 in [-.8,-.2,0,.2,.8]:mid(383.2+70.2*np.sign(v6)*np.sqrt(abs(v6)/.8),339,('%+.1f'%v6 if v6 else '0'),5.9,D)

sect(10,353,324,'入院首日同期    ·    外周柱高 0–100 组标本',7.4)
sect(345,353,164,'患者内纵向    ·    外周柱高 0–350 份',7.2,'#d8ebe4')
rule(338,362,338,635,L,.5)
axes6=[]
proteins6={'O60331':'PIP5K1C','Q9P2E3':'ZNFX1','Q16610':'ECM1','O00481':'BTN3A1','P07858':'CTSB'}
# https://rest.uniprot.org/uniprotkb/ ; human primary gene symbols
def countbadge(a,th,nn,hue):
 x0,y0=xy6(th,53.75)
 a.text(x0,y0,str(nn),size=6.25,color='white',ha='center',va='center',weight='bold',zorder=8)

def sector(ax0,r0,r1,ang,stop,c):
 ax0.add_patch(Wedge((0,0),r1,90-stop,90-ang,width=r1-r0,fc=c,ec='none'))
cc6={'MP8544':'#147f78','MN11085':'#5869a5','MN1952':'#ab6319','MN7761':'#ad6088','MP9692':'#546c6f','B. wexlerae':'#b5651e','C. striatum':'#855698','S. infantis':'#197d88'}
def xy6(th,rad):return np.sin(np.deg2rad(th))*rad,np.cos(np.deg2rad(th))*rad
def cat6(sub):
 if sub[0]['layer']=='within':
  w=sub[0]['name_x1orig'].split();return w[0][0]+'. '+w[1]
 return sub[0]['node'].split(':')[1]
def bynode6(data):
 return [[q for q in data if q['node']==node] for node in dict.fromkeys(q['node'] for q in data)]
for j,(cx,series,head,ratio) in enumerate([(86,bynode6(g1),['菌种与代谢峰','代谢峰与蛋白'],'34 / 62'),(254,bynode6(ff),['通路与代谢峰','代谢峰与蛋白'],'34 / 34'),(422,gw0,['菌种与通路','菌种与代谢峰'],'67 / 67')]):
 for t in range(2):
  tx=cx-47+75*t
  mid(tx-14,369,['外','内'][t],6.6,D,True)
  mid(tx+15,369,head[t],7.05,K,True)
 a=ax(cx-77,374,154,154,True);axes6.append(a);a.set(xlim=(-77,77),ylim=(-77,77),aspect='equal')
 gap=3.5;angle=gap/2;step=(360-gap*len(series))/sum(map(len,series))
 found=[]
 for k,sub in enumerate(series):
  lo=angle;hi=lo+len(sub)*step;name6=cat6(sub);hue=cc6[name6]
  sector(a,49.25,58.25,lo,hi,hue)
  maxn=100 if j<2 else 350
  for rad in [58.9,65.4,71.9]:
   a.add_patch(mpl.patches.Arc((0,0),2*rad,2*rad,theta1=90-hi,theta2=90-lo,lw=.38,ec='#c1cdd3',zorder=.5))
  uniform=(j>0 and len(set((q['edge2'],q['same_sample'],q['beta2']) for q in sub))==1)
  if uniform:sector(a,26.6,36.5,lo,hi,shade(sub[0]['beta2']))
  for m,q in enumerate(sub):
   orig=lo+step*m
   sector(a,37.7,48.05,orig+.22,orig+step-.22,shade(q['beta1']))
   num6=int(q['same_sample']);real6=int(q['all_observed'])
   assert 0<=real6<=num6<=maxn
   for total6,col6 in [(num6,'#c9d4db'),(real6,'#394d60')]:
    sector(a,58.9,58.9+13*total6/maxn,orig+.12*step,orig+.88*step,col6)
   if not uniform:sector(a,26.6,36.5,orig+.22,orig+step-.22,shade(q['beta2']))
   if (q['name_x1orig']=='Rothia mucilaginosa' and q['same_sample']=='60') or (q['left1orig']=='function:COLANSYN-PWY' and q['node']=='peak:MP8544') or (q['right1orig']=='function:GLCMANNANAUT-PWY' and q['right2orig']=='peak:MP11509'):
    found.append((orig,q))
  countbadge(a,(lo+hi)/2,len(sub),hue)
  angle=hi+gap
 assert len(found)==1
 th,ex=found[0];theta=th+step/2
 a.add_patch(Wedge((0,0),48.45,90-th-step,90-th,width=22.25,fc='none',ec=K,lw=.85))
 u,v0=xy6(theta,75.3)
 a.scatter(u,v0,s=61,c=K,edgecolors='white',linewidths=.3,clip_on=False)
 a.text(u,v0,'ABC'[j],ha='center',va='center',color='white',size=5.8,weight='bold')
 a.text(0,8,ratio,ha='center',va='center',size=9.75,weight='bold',color=K)
 a.text(0,-2.2,'可估计 / 候选',ha='center',va='center',size=6.1,color=D)
 count6=[int(q['same_sample']) for sub in series for q in sub]
 note6=(str(min(count6)) if min(count6)==max(count6) else str(min(count6))+'–'+str(max(count6)))+(' 组' if j!=2 else ' 份')
 a.text(0,-13,note6,ha='center',va='center',size=6.7,color=U,weight='bold')
 x6=cx-75
 rect(x6,526,150,10,'#edf3f5')
 for xp,tt,aa in [(8,['代谢峰','代谢峰','菌种'][j],'left'),(57 if j==0 else 61,'组合数','center'),(72 if j==0 else 76,'血浆蛋白' if j<2 else '代谢峰','left'),(148,'内环 β','right')]:
  txt(x6+xp,531,tt,6.45,D,True,aa)
 for i,sub in enumerate(series):
  y6=543+12*i if j<2 else 545+16*i
  label=cat6(sub);hue=cc6[label]
  rect(x6,y6-3.4,4.5,6.8,hue)
  txt(x6+7,y6,label,6.55 if j<2 else 6.45,K,j<2,'left',j==2)
  mid(x6+(57 if j==0 else 61),y6,str(len(sub)),6.95,hue,True)
  assert len(set(q['right2orig'] for q in sub))==1
  other=sub[0]['right2orig'].split(':')[1]
  txt(x6+(72 if j==0 else 76),y6,proteins6[other] if j<2 else other,6.38,K,False)
  bvals=[float(q['beta2']) for q in sub]
  b0,b1=min(bvals),max(bvals)
  assert b0*b1>0
  bt=fmt(b0) if b0==b1 else ('%+.2f～%+.2f'%(b0,b1))
  txt(x6+149,y6,bt,6.75 if b0==b1 else 5.95,normcolor(b0),True,'right')
  if i<len(series)-1:rule(x6,y6+(6 if j<2 else 8),x6+150,y6+(6 if j<2 else 8),H,.4)
  print(j,label,len(sub),other,b0,b1)
 rect(x6,593,150,11,'#ebf3f5')
 mid(x6+7,598.5,'ABC'[j],7,K,True)
 mid(cx+5,598.5,['黏液罗氏菌   ·   60 组标本','COLANSYN-PWY   ·   94 组标本','婴儿链球菌   ·   74 人'][j],6.75,K,True)
 for ix,tag in enumerate([['菌种与 MP8544','MP8544 与 PIP5K1C'],['通路与 MP8544','MP8544 与 PIP5K1C'],['菌种与 GLCMANNANAUT-PWY','菌种与 MP11509']][j]):
  val=float(ex['beta'+str(ix+1)]);y6=614+14*ix
  txt(x6+2,y6,['外','内'][ix],6.7,D,True)
  txt(x6+15,y6,tag,6.45 if j==2 else 6.95,K)
  txt(x6+148,y6,fmt(val),7.2,normcolor(val),True,'right')
check(axes6)
rule(11,635,508,635,L,.55)
txt(11,642,'色环数字为各组组合数。外周柱高为共同标本数，环心标注可估计组合数与候选组合数之比，以及各组合的标本数范围。',6.45,D)
txt(11,653,'由顶部顺时针读图。两环按组合对齐，内环 β 列示斜率或其范围。颜色按斜率绝对值的平方根分级。A–C 对应下方实例。',6.45,D)
txt(11,664,'右图依次纳入 79、108、74 人，三项均实测的深咳痰份数 / 总份数为 207/219、332/334、191/209。详见补充表 S42d、S42f。',6.45,D)
with open('P23_O6f_index.tsv','w',encoding='utf-8-sig',newline='') as zzz:
 writer=csv.writer(zzz,delimiter='\t')
 cols='edge1 edge2 node left1orig right1orig left2orig right2orig beta1 beta2 people admissions same_sample all_observed'.split()
 writer.writerow(['panel','ordinal','source']+cols)
 for ix,sub in enumerate([g1,ff]+gw0):
  for ii,q in enumerate(sub): writer.writerow([['首日菌种','首日通路','B. wexlerae','C. striatum','S. infantis'][ix],ii+1,'S42f' if ix==1 else 'S42d']+[q[k] for k in cols])
end()