import os,sys,pickle,json,zipfile,re,hashlib,importlib.util
from pathlib import Path
assert os.getenv('SLURM_JOB_ID')
W=Path.cwd();B=W.parent/'P23_S7_20261223_R1';J=W.parent/'P23_S7_pool_20261223_R1';S=W.parent/'P23_S8_20261223_R1'
def get(f):return pickle.load(open(f,'rb'))
sys.modules['numexpr']=sys.modules['bottleneck']=None
import pandas as pd,numpy as np

def T(k):
 f=next(i for r in [J,B,S] for i in (r/('out_'+k+'.tsv.gz'),r/(k+'.tsv')) if i.exists())
 return pd.read_csv(f,sep='\t',low_memory=False)
R=json.load(open('../P23_R9_20261225/ref.json'))
def r(i):return R[str(i)][1:]
rs=['R1','R2','R3']
fs=[i[0]for i in r(55) if i[1:3]==['N2','13']]
import matplotlib as mpl
mpl.use('agg')
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
from matplotlib.colors import ListedColormap
from PIL import Image
fm.fontManager.addfont('/usr/share/fonts/wqy-microhei/wqy-microhei.ttc')
navy,blue,red,green,gold,gray='#183346','#36669D','#C35534','#11867C','#D4A447','#9AAEBC'
pal=[blue,green,red,gold,'#865A9E','#4CAFBB','#A5724D','#DD8DAD','#576D59',gray]
mpl.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Micro Hei'],'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#ABB9C3','axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'xtick.labelsize':9,'ytick.labelsize':9,'axes.titlesize':12,'legend.fontsize':8,'legend.frameon':False,'pdf.fonttype':42,'axes.unicode_minus':False,'text.color':navy})
mpl.rcParams.update({'axes.linewidth':.65,'axes.titleweight':'bold','axes.titlepad':10,'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.titlelocation':'left'})
mpl.rcParams['pdf.compression']=0
rng=np.random.default_rng(123)
def fig(w=13,h=12):
 return plt.figure(figsize=(w,h),layout='constrained')
def ax(f,g,title=''):
 z=f.add_subplot(g);z.set_title(title,loc='left',pad=10,fontweight='bold');z.tick_params(length=2);return z

def applystyle(f,key):
 from matplotlib.text import Text
 from matplotlib.ticker import FixedLocator
 for ax0 in f.axes:
  for axis in (ax0.xaxis,ax0.yaxis):
   for l in axis.get_ticklabels():
    if re.search(r'[A-Z](?:\.|[a-z]{2,}) [a-z]{3,}',l.get_text()):l.set_style('italic')
 for o in f.findobj(Text):
  t0=o.get_text()
  if '痰液' in t0:t0=t0.replace('痰液','深咳痰')
  if re.search(r'[A-Z](?:\.|[a-z]{2,}) [a-z]{3,}',t0) and not re.search('log|rate|abundance',t0):
   o.set_style('italic')
  o.set_text(t0)

def save(f,key):
 applystyle(f,key)
 f.set_constrained_layout_pads(w_pad=.095,h_pad=.12,hspace=.07,wspace=.06)
 f.savefig(key+'.png',dpi=265,bbox_inches='tight',pad_inches=.15);f.savefig(key+'.pdf',dpi=265,bbox_inches='tight',pad_inches=.15)
 im=Image.open(key+'.png').convert('RGB');im.thumbnail((2120,2550));im.save(key+'_w.png')
 mpl.rcParams['svg.fonttype']='none';f.savefig(key+'.svg',dpi=265,bbox_inches='tight',pad_inches=.15)
 im.thumbnail((745,880));im.save(key+'_p.png');plt.close(f);print('DONE',key)
def duo(t1,t2,h=5):
 f=fig(12,h);g=f.add_gridspec(1,2);return f,ax(f,g[0],'a   '+t1),ax(f,g[1],'b   '+t2)
def render(n):
 print('START',n);key='S%02d'%n
 if n==14:
  f,z,w=duo('有效贡献物种数','最大贡献比例');b=T('D06levels')
  for i,h in enumerate(fs):
   for zz,k in [(z,'mean_N2'),(w,'median_top')]:zz.plot(rs,b[b.function==h].set_index('rnd').loc[rs,k],marker='o',color=pal[i],label=h)
  z.set_ylabel('均值');w.set_ylabel('比例中位数');w.legend(loc='upper left',bbox_to_anchor=(1,1))
  save(f,key)
render(14)
