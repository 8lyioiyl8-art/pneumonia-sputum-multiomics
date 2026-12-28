# P23 | original data panels, review only. No new inference.
import sys,io,os,csv,math,json
sys.path.insert(0,'.')
from zipfile import ZipFile
from openpyxl import load_workbook
from collections import defaultdict,Counter
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager as fm,pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle,PathPatch,Circle,Ellipse,Wedge,Polygon, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.path import Path
from matplotlib.colors import LinearSegmentedColormap as cm
from audit_panel_alignment import require_matplotlib_panel_alignment
import numpy as np
from PIL import Image
import docx
fm.fontManager.addfont('/usr/share/fonts/wqy-microhei/wqy-microhei.ttc')
K='#17232C';D='#51616D';L='#D5DFE2';H='#ECF1F3';T='#108880';O='#ED8651';P='#8963AA';M='#D35069';B='#3E79B2';Y='#DBAB43';S='#87BABC';U='#354A76';G='#ABB7C0'
mpl.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Micro Hei','sans-serif'],'svg.fonttype':'none','font.size':7.2,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':K,'xtick.color':K,'ytick.color':K,'axes.labelcolor':K,'axes.linewidth':.55,'xtick.labelsize':6.6,'ytick.labelsize':6.6,'text.color':K,'axes.labelsize':7,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,'xtick.major.pad':2,'ytick.major.pad':2,'legend.frameon':False,'axes.labelpad':2,'lines.linewidth':.8,'savefig.facecolor':'white'})
z=ZipFile('../P23_R9_20261225/sources9.zip');v=ZipFile('../P23_R9_20261225/tabs9.zip')
books={}
def vals(sn):
 i=int(sn[1:3]);key=sum(i>t for t in (8,20,27,34))+1
 if key not in books:books[key]=load_workbook(io.BytesIO(v.read('V%d.xlsx'%key)),read_only=True)
 it=iter(books[key][sn].values);h=next(it);return [dict(zip(h,x)) for x in it]
def get(n):
 return list(csv.DictReader(io.StringIO((v if n.startswith('S') else z).read(n+'.tsv').decode('utf-8-sig')),delimiter='\t'))
def col(rr,k):return np.array([float(r[k]) for r in rr])
def start(n,y=510):
 global fig,no,h,qa
 no='P23_P6f_'+n;h=y;qa=[]
 fig=plt.figure(figsize=(520/72,h/72),dpi=120)
def ax(x,y,w,t,off=False):
 a=fig.add_axes([x/520,1-(y+t)/h,w/520,t/h])
 if off:a.axis('off');a.set(xlim=(0,w),ylim=(t,0))
 return a
def txt(x,y,s,size=7.2,c=K,b=False,ha='left',i=False,rot=0):
 return fig.text(x/520,1-y/h,s,ha=ha,va='center',fontsize=size,color=c,weight='bold' if b else 'normal',style='italic' if i else 'normal',rotation=rot)
def mid(x,y,s,size=7.2,c=K,b=False):return txt(x,y,s,size,c,b,'center')
def panel(s,x,y,name=''):
 txt(x,y,s,11,'#0D181F',True)
 if name:txt(x+14,y,name,8.1,K,True)
def rule(x,y,u,w,c=L,lw=.6,sty='-'):
 fig.add_artist(Line2D([x/520,u/520],[1-y/h,1-w/h],color=c,lw=lw,ls=sty,transform=fig.transFigure))
def rect(x,y,w,t,c):
 fig.add_artist(Rectangle((x/520,1-(y+t)/h),w/520,t/h,facecolor=c,edgecolor='none',transform=fig.transFigure))
def key(x,y,s,c,sz=6.9):
 rect(x,y-2.8,6,5.6,c);txt(x+9,y,s,sz)
def grid(a,dim='y'):
 a.set_axisbelow(True);a.grid(axis=dim,color=H,lw=.55)
def check(axes):
 qa.append(axes)
def end():
 fig.canvas.draw()
 for j,axes in enumerate(qa):
  ids=list('abcdefghijklmn')[:len(axes)]
  require_matplotlib_panel_alignment(fig,json_out=no+'_align%d.json'%j,axes=axes,panel_ids=ids,row_groups=[ids])
 fig.savefig(no+'.png',dpi=300);fig.savefig(no+'.svg');pdf.savefig(fig)
 x0,y0,x1,y1={'02':(2,0,239,168),'03':(1,163,291,335),'05':(0,428,520,588),'06':(0,317,520,674)}[no[-2:]]
 fig.savefig(no+'detail.png',bbox_inches=mpl.transforms.Bbox.from_extents(x0/72,(h-y1)/72,x1/72,(h-y0)/72),dpi=300)
 img=Image.open(no+'.png').convert('RGB');img.thumbnail((1144,1520),Image.Resampling.LANCZOS);img.save(no+'_web.png')

 print(no,flush=True);plt.close(fig)
def strip(a,data,cs,w=.62,pts=True):
 for j,(xx,c) in enumerate(zip(data,cs)):
  xx=np.array(xx);xx=xx[np.isfinite(xx)]
  if len(xx)<1:continue
  if pts:a.scatter(j+np.random.default_rng(j+9).uniform(-.29,.29,len(xx)),xx,c=c,s=4,edgecolors='none',alpha=.57,zorder=2)
  a.boxplot([xx],positions=[j],widths=w,showfliers=not pts,manage_ticks=False,patch_artist=True,boxprops={'facecolor':mpl.colors.to_rgba(c,.27),'edgecolor':c,'linewidth':.75},medianprops={'color':K,'linewidth':1.05},whiskerprops={'color':c,'linewidth':.7},capprops={'color':c,'linewidth':.7},flierprops={'marker':'.','markersize':1})
 a.set_xlim(-.6,len(data)-.4)
def ribbon(a,x1,lo,hi,x2,b1,b2,c,alpha=.7):
 d=(x2-x1)*.47
 a.add_patch(PathPatch(Path([(x1,lo),(x1+d,lo),(x2-d,b1),(x2,b1),(x2,b2),(x2-d,b2),(x1+d,hi),(x1,hi),(x1,lo)],[1,4,4,4,2,4,4,4,79]),fc=c,ec='none',alpha=alpha))
def normcolor(b):return B if b>0 else M
def zero(a):
 a.axhline(0,color='#97A2AC',ls=(0,(3,2)),lw=.56,zorder=0);a.axvline(0,color='#97A2AC',ls=(0,(3,2)),lw=.56,zorder=0)
def ci(a,y,b,lo,hi,c=T,m='o'):
 a.plot([lo,hi],[y,y],lw=1,color=c,solid_capstyle='round');a.scatter([b],[y],s=14,marker=m,c=c,edgecolors='white',lw=.38,zorder=3)
def fmt(b):return '%+.3f'%float(b)
AB='Acinetobacter baumannii';CS='Corynebacterium striatum';rs=['R1','R2','R3']
def sect(x,y,w,name,fs=7.2,color='#c6e9ee'):
 rect(x,y-5,w,10,color)
 mid(x+w*.5,y,name,fs,K,True)

def init6(choice):
 global fig,h,no,qa
 start(choice,674)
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
import hashlib
def sha(n):return hashlib.sha256(open(n,'rb').read()).hexdigest()
assert sha('P23_O6f_legend.tsv')=='68f0eff1e5bdcc7db4f928ef60fc8828cf7d50d71a094d11adb911ce6b50194e'
with open('P23_O6f_legend.tsv',encoding='utf-8-sig') as ff:source=list(csv.DictReader(ff,delimiter='\t'))
data6=[[q for q in source if q['位置']==tag] for tag in '左中右']
assert list(map(len,data6))==[34,34,67]
ids6=[5,13,62]
assert [r[i]['菌种'] if j!=1 else r[i]['通路'] for j,(r,i) in enumerate(zip(data6,ids6))]==['Rothia mucilaginosa','COLANSYN-PWY','Streptococcus infantis']
for j,rs0 in enumerate(data6):
 assert all(int(q['顺时针序号'])==i+1 for i,q in enumerate(rs0))
 for q in rs0:
  q['n']=int(q['共同标本数组或份']);q['seen']=int(q['三项均实测组或份'])
  q['x']=float(q['外环斜率']);q['y']=float(q['内环斜率'])
  assert q['seen']<=q['n'] and abs(q['x'])<.8 and abs(q['y'])<.4
def groups(rr):
 return [[q for q in rr if q['分组']==v] for v in dict.fromkeys(q['分组'] for q in rr)]
names6=['首日同期  ·  菌种','首日同期  ·  通路','患者内纵向  ·  菌种']
pairs=[('菌种与峰','峰与蛋白'),('通路与峰','峰与蛋白'),('菌种与通路','菌种与峰')]
count6=['34 / 62','34 / 34','67 / 67']
chues={'MP8544':'#087e79','MN11085':'#57599D','MN1952':'#b16415','MN7761':'#a64677','MP9692':'#526c81','Blautia wexlerae':'#b8651c','Corynebacterium striatum':'#79549c','Streptococcus infantis':'#0a7885'}
clr=['#315d86','#315d86','#176856']
def tag6(q,j):
 if j!=2:return q['代谢峰'],q['血浆蛋白']
 return q['菌种'][0]+'. '+q['菌种'].split()[1],q['代谢峰']
heat=cm.from_list('bipolar',['#8c1b4b','#d34260','#f3a28f','#fff9f1','#93d1dd','#347fb6','#193f72'],512)
def shade6(v):return heat(.5+.5*np.sign(v)*np.sqrt(abs(v)/.8))
def box6(x,y,w,t):
 fig.add_artist(Rectangle((x/520,1-(y+t)/h),w/520,t/h,facecolor='none',edgecolor=K,lw=.84,transform=fig.transFigure,zorder=5))
def label6(x,y,msg,w=10,c=K):
 rect(x-w/2,y-4.4,w,8.8,c);mid(x,y,msg,6.65,'white',True)
def obj6(j):return ['黏液罗氏菌','COLANSYN-PWY','婴儿链球菌'][j]
def Aplot():
 panel('f',9,331,'同一组标本中的两项关联')
 key(152,331,'三项均实测','#374f65',6.4);key(210,331,'未全部实测','#bfced6',6.4)
 txt(291,331,'斜率 β',6.9,K,True)
 for i in range(201):rect(335+i*.77,328,.8,5.8,heat(i/200))
 for k in [-.8,-.2,0,.2,.8]:mid(412+77*np.sign(k)*np.sqrt(abs(k)/.8),340,('%+.1f'%k if k else '0'),6,D)
 for j,rr in enumerate(data6):
  y=353+99*j
  rect(10,y-5.6,499,11.2,['#e5eff5','#e5eff5','#e0f0eb'][j]);rect(10,y-5.6,2.4,11.2,clr[j])
  txt(16,y,names6[j],7.5,clr[j],True)
  txt(113,y,'可估计 / 候选组合   '+count6[j],6.8,K,True)
  txt(506,y,['20–72 组首日标本','94 组首日标本','209–334 份深咳痰'][j],6.8,D,False,'right')
  gs=groups(rr);w=(330-(len(gs)-1)*3.2)/len(rr)
  txt(11,y+16,'代谢峰' if j!=2 else '菌种',6.22,D)
  txt(65,y+16,'蛋白' if j!=2 else '代谢峰',6.22,D)
  txt(111,y+16,'组合数',6.2,D,False,'right')
  rule(121,y+11,121,y+66)
  for iy,t in enumerate(['标本数',*pairs[j],'分组']):
   txt(171,y+[19,35,48,61][iy],t,6.62,D,False,'right')
  ix=0
  for k,sub in enumerate(gs):
   hue=chues[sub[0]['分组']];g,t=tag6(sub[0],j)
   xx=177+ix*w+k*3.2;yy=y+28+k*(11.6 if j!=2 else 16)
   rect(11,yy-3.4,3.2,6.8,hue)
   txt(17,yy,g,6.42,hue,j!=2,'left',j==2);txt(65,yy,t,6.15,K)
   txt(110,yy,str(len(sub)),6.8,hue,True,'right')
   length=len(sub)*w;rect(xx,y+56.5,length,8.7,hue)
   caption=g+'   ·   '+str(len(sub)) if length>64 else str(len(sub))
   txt(xx+length*.5,y+60.75,caption,6.13,'white',j<2,'center',j==2)
   merge=(len(set(q['y'] for q in sub))==1 and j!=0)
   if merge:
    bv=sub[0]['y'];rect(xx,y+42,length,11.7,shade6(bv))
    if length>=18:mid(xx+length/2,y+47.9,fmt(bv) if length>=27 else ('%+.2f'%bv),6.5 if length>=27 else 5.65,'white' if abs(bv)>.195 else K,True)
   for m,q in enumerate(sub):
    xp=xx+m*w;pw=w-.48
    for key0,color in [('n','#bfced6'),('seen','#374f65')]:
     bar=q[key0]*16.2/(100 if j!=2 else 350);rect(xp+.24,y+27-bar,pw,bar,color)
    rect(xp+.24,y+29,pw,11.7,shade6(q['x']))
    if not merge:rect(xp+.24,y+42,pw,11.7,shade6(q['y']))
    if ix==ids6[j]:box6(xp,y+28.6,w,12.5 if merge else 25.55);ex=q;exx=xp+w/2
    ix+=1
  assert ix==len(rr)
  rule(exx-w*.5,y+27.8,exx+w*.5,y+27.8,K,.95)
  label6(16,y+76,'ABC'[j])
  txt(26,y+76,obj6(j),6.25,K,True)
  xbase=177
  txt(111,y+76,('%d 组' if j!=2 else '%d 份')%ex['n'],6.38,D,True,'right')
  right1=ex['通路'] if j==2 else ex['代谢峰']
  lab1=['菌种','通路','菌种'][j]+'与 '+right1
  lab2=(ex['代谢峰']+' 与 '+ex['血浆蛋白']) if j!=2 else '菌种与 '+ex['代谢峰']
  pos1=299
  txt(xbase,y+76,lab1,6.5,K);txt(pos1,y+76,fmt(ex['x']),7,normcolor(ex['x']),True)
  txt(365,y+76,lab2,6.5,K);txt(506,y+76,fmt(ex['y']),7,normcolor(ex['y']),True,'right')
 rule(10,638,509,638)
 txt(10,647,'每列为一个组合，同列两项关联在相同标本中估计。各组内按上行斜率排序，下行共用的估计合并显示。黑框对应各组图下方的实例。',6.5,D)
 txt(10,658,'首日柱高范围为 0–100 组，纵向为 0–350 份。热图按斜率绝对值的平方根着色。组合数表示可估计的配对关系，详见补表 S42d、S42f。',6.3,D)

def Bplot():
 panel('f',9,331,'同一组标本中两项关联的方向与强度')
 txt(505,331,'每点一个组合    /    黑圈标记下方实例',6.8,D,False,'right')
 sect(10,347,328,'入院首日同期',7.55,'#e3eef5');sect(347,347,162,'患者内纵向',7.55,'#e0f0eb')
 axes=[]
 for j,rr in enumerate(data6):
  x0=10+168.5*j
  mid(x0+80,362,['菌种、代谢峰与血浆蛋白','通路、代谢峰与血浆蛋白','菌种、通路与代谢峰'][j],7.35,K,True)
  mid(x0+80,373,'可估计 / 候选组合    '+count6[j],6.6,D)
  xlim=.4 if j<2 else .8
  a=ax(x0+26,385,130,106);axes.append(a)
  a.set(xlim=(-xlim,xlim),ylim=(-.4,.4),xticks=np.linspace(-xlim,xlim,5),yticks=np.linspace(-.4,.4,5))
  a.set_yticklabels(['−0.4','−0.2','0','0.2','0.4'])
  a.set_xticklabels([('%.1f'%v if v else '0') for v in np.linspace(-xlim,xlim,5)])
  a.tick_params(axis='both',labelsize=5.95,pad=1.7,length=2)
  a.spines['left'].set_visible(False);a.spines['bottom'].set_visible(False)
  for xb in [0,-xlim]:a.add_patch(Rectangle((xb,(0 if xb==0 else -.4)),xlim,.4,fc='#eaf2f4',lw=0,zorder=0))
  a.axvline(0,lw=.65,color='#748e9b',ls=(0,(2.3,2)));a.axhline(0,lw=.65,color='#748e9b',ls=(0,(2.3,2)))
  txt(x0+2,438,pairs[j][1]+'  β',6.6,K,False,'center',False,90);mid(x0+91,511,pairs[j][0]+'  β',6.7,K)
  gs=groups(rr)
  for k,sub in enumerate(gs):
   hue=chues[sub[0]['分组']]
   xx=col(sub,'x');yy=col(sub,'y')
   a.scatter(xx,yy,s=21 if j==0 else 17,marker=['o','D','s','^'][k],color=hue,alpha=.71,ec='white',lw=.35,zorder=3)
   a.vlines(xx,.369,.398,color=hue,lw=.68,alpha=.72,zorder=1)
  ex=rr[ids6[j]]
  a.scatter([ex['x']],[ex['y']],s=63,fc='none',ec=K,lw=.88,zorder=6)
  a.scatter([ex['x']],[ex['y']],s=10,fc=K,ec='white',lw=.4,zorder=7)
  dx,dy=[(-21,10),(-25,-20),(-16,19)][j]
  a.annotate('ABC'[j],xy=(ex['x'],ex['y']),xytext=(dx,dy),textcoords='offset points',size=7.4,ha='center',va='center',weight='bold',color=K,arrowprops=dict(arrowstyle='-',lw=.68,shrinkB=4.9,shrinkA=2.8,color=K))
  rect(x0,520,161,10,'#edf3f5')
  txt(x0+10,525,'代谢峰' if j!=2 else '菌种',6.35,D,True)
  txt(x0+60,525,'蛋白' if j!=2 else '代谢峰',6.35,D,True)
  mid(x0+106,525,'组合数',6.25,D,True)
  txt(x0+158,525,'实测 / 总数',6.22,D,True,'right')
  for k,sub in enumerate(gs):
   hue=chues[sub[0]['分组']];g,t=tag6(sub[0],j)
   y=538+k*(11.8 if j!=2 else 16)
   fig.add_artist(Line2D([(x0+4.8)/520],[1-y/h],marker=['o','D','s','^'][k],color=hue,ms=4.8,mew=0,transform=fig.transFigure))
   txt(x0+10,y,g,6.46,hue,j!=2,'left',j==2);txt(x0+60,y,t,6.4,K)
   mid(x0+106,y,str(len(sub)),6.6,K,True)
   denom={(q['seen'],q['n']) for q in sub}
   lab='%d / %d'%next(iter(denom)) if len(denom)==1 else ('%d–%d 组*'%(min(col(sub,'n')),max(col(sub,'n'))))
   txt(x0+158,y,lab,6.15,D,False,'right')
  rect(x0,586,161,11,'#eaf2f4');label6(x0+5.5,591.5,'ABC'[j],11)
  txt(x0+15,591.5,obj6(j),6.65,K,True);txt(x0+158,591.5,'%d / %d'%(ex['seen'],ex['n']),6.35,D,True,'right')
  for t,ss in enumerate([['菌种与 MP8544','MP8544 与 PIP5K1C'],['通路与 MP8544','MP8544 与 PIP5K1C'],['菌种与 GLCMANNANAUT-PWY','菌种与 MP11509']][j]):
   y=607+12.7*t
   txt(x0+2,y,['横','纵'][t],6.4,D);txt(x0+14,y,ss,6.53,K)
   value=ex['xy'[t]];txt(x0+158,y,fmt(value),7.05,normcolor(value),True,'right')
 check(axes)
 rule(10,630,509,630)
 txt(10,640,'浅色象限内两项关联同向，白色象限内两项关联反向。顶部短线标出横轴位置。共用纵轴估计时点呈水平排列，邻近点可重叠。',6.38,D)
 txt(10,651,'实测 / 总数为三项均实测的标本数与共同标本总数。首日按组、纵向按份计。* 各组合标本数有差异，仅列总数范围。',6.38,D)
 txt(10,662,'斜率按对应模型的尺度解读。横纵轴分别表示两项关联，不表示中介作用。详见补表 S42d、S42f。',6.38,D)
pdf=PdfPages('P23_P6f_AB.pdf')
for choice,fn in zip('AB',[Aplot,Bplot]):
 init6(choice);fn();fig.canvas.draw()
 for jj,axs in enumerate(qa):
  ids=list('abcdefghij')[:len(axs)]
  require_matplotlib_panel_alignment(fig,json_out=no+'_align%d.json'%jj,axes=axs,panel_ids=ids,row_groups=[ids])
 fig.savefig(no+'.png',dpi=300);fig.savefig(no+'.svg');pdf.savefig(fig)
 fig.savefig(no+'_detail.png',bbox_inches=mpl.transforms.Bbox.from_extents(0,0,520/72,(674-317)/72),dpi=290)
 im=Image.open(no+'.png').convert('RGB')
 prev=Image.open('P23_O06.png').convert('RGB')
 assert im.crop((0,0,im.width,1316)).tobytes()==prev.crop((0,0,im.width,1316)).tobytes()
 im.thumbnail((1144,1520),Image.Resampling.LANCZOS);im.save(no+'_web.png')
 print(choice,'135 combos; 6a-e identical to O');plt.close(fig)
pdf.close()
