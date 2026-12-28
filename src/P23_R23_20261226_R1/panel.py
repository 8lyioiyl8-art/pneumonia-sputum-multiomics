import zipfile
from PIL import Image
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
R=json.load(open('../P23_103_20261224_R1/ref.json'))
def r(i):return R[str(i)][1:]

a=get(J/'pool.pkl')[0]
import matplotlib as mpl
mpl.use('agg')
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
from matplotlib.colors import ListedColormap
from PIL import Image
fm.fontManager.addfont('/usr/share/fonts/wqy-microhei/wqy-microhei.ttc')
navy,blue,red,green,gold,gray='#152D45','#326BB0','#C14B32','#00857D','#E2A83B','#9FAFBB'
pal=[blue,green,red,gold,'#865A9E','#4CAFBB','#A5724D','#DD8DAD','#576D59',gray]
mpl.rcParams.update({'font.family':['DejaVu Sans','WenQuanYi Micro Hei'],'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#ABB9C3','axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'xtick.labelsize':9,'ytick.labelsize':9,'axes.titlesize':12,'legend.fontsize':8,'legend.frameon':False,'pdf.fonttype':42,'axes.unicode_minus':True,'text.color':navy})
rng=np.random.default_rng(123)
def fig(w=13,h=12):
 return plt.figure(figsize=(w,h),layout='constrained')
def ax(f,g,title=''):
 z=f.add_subplot(g);z.set_title(title,loc='left',pad=10,fontweight='bold');z.tick_params(length=2);return z
def save(f,key):
 f.set_constrained_layout_pads(w_pad=.095,h_pad=.12,hspace=.07,wspace=.06)
 f.savefig(key+'.png',dpi=300)
 for ax0 in f.axes:
  ax0.set_rasterization_zorder(None)
  for cl in ax0.collections:cl.set_rasterized(False)
 f.savefig(key+'.pdf',dpi=220)
 im=Image.open(key+'.png').convert('RGB');im.thumbnail((1610,2040));im.save(key+'_w.png')
 im.thumbnail((745,880));im.save(key+'_p.png');plt.close(f);print('DONE',key)
def ci(z,i,b,lo,hi,c=blue):
 z.hlines(i,lo,hi,color=c,lw=1.65);z.scatter(b,i,color=c,s=23,zorder=4)
def yl(z,n):
 z.set_yticks(range(len(n)),n);z.set_ylim(len(n)-.45,-.55)
def zero(z,b=0):z.axvline(b,color=gray,lw=.8,ls='--',zorder=-1)
def line(z,x,lab,scale=1,c=blue):
 w=x.to_numpy(float)*scale;z.plot(w.T,c=gray,alpha=.45,lw=.6);z.plot(w.mean(0),c=c,lw=2.5,marker='o');z.set_xticks(range(len(lab)),lab)
def strip(z,x,y,c):
 z.scatter(x+rng.uniform(-.13,.13,len(y)),y,s=10,alpha=.45,c=c,lw=0)
 q,m,p=np.nanpercentile(y,[25,50,75]);z.vlines(x,q,p,color=navy,lw=2.5);z.scatter(x,m,color='white',edgecolor=navy,zorder=5)
def stack(z,b,colors):
 w=b.div(b.sum(1),axis=0).fillna(0)*100
 for j,h in enumerate(w):z.barh(range(len(w)),w[h],left=w.iloc[:,:j].sum(1),color=colors[j],label=h,height=.72)
 z.set_xlim(0,100);z.set_xlabel('比例 (%)')
def dot(z,x,y,c):
 zero(z);z.axhline(0,color=gray,lw=.8,ls='--');z.scatter(x,y,s=20,alpha=.57,c=c,edgecolors='white',lw=.25,rasterized=False)
def mesh(z,x,cmap='viridis',**kw):
 im=z.pcolormesh(np.arange(len(x.columns)+1)-.5,np.arange(len(x)+1)-.5,x.values.astype(float),cmap=cmap,**kw)
 z.invert_yaxis();z.set_yticks(range(len(x)),x.index);z.set_xticks(range(len(x.columns)),x.columns,rotation=35,ha='right')
 return im
def safe(fun):
 import traceback
 try:fun()
 except Exception:traceback.print_exc()
plt.rcParams['axes.formatter.use_mathtext']=False

def duo(t1,t2,h=5):
 f=fig(12,h);g=f.add_gridspec(1,2);return f,ax(f,g[0],'a   '+t1),ax(f,g[1],'b   '+t2)
def bars(z,w,col=blue):
 w=w.sort_values();z.barh(range(len(w)),w,color=col);z.set_yticks(range(len(w)),[str(x)for x in w.index])
def ext(k):return pd.read_csv('ext_'+k+'.tsv',sep='\t')
def render(n):
 print('START',n);key='S%02d'%n


 if n==15:
  f,z,w=duo('质谱特征的筛选','反应与化合物注释');m=T('rr_E01_features');b=pd.DataFrame({k:[len(b),int(b.ok.sum()),int(b.rep.sum())]for k,b in a.groupby('mode')},index=['全部特征','合格峰','代表峰']);b.plot.bar(ax=z,color=[green,blue],rot=0);z.set_ylabel('峰数');bars(w,m.classification.fillna('unclassified').value_counts().rename({'exact':'结构标识一致','no_link':'未匹配反应','review':'结构归属不确定','proton_only':'仅质子化标记不同','unclassified':'未分类'}),green);w.set_xlabel('质谱特征数')
 if n==16:
  f,z,w=duo('同次入院内的关联','各时段改变量的关联');m=T('checked').query("family=='E03' and mode=='within' and q<.05").drop_duplicates(['x','y']);print('E03',m.shape)
  if len(m)!=3:m=m[m.y.isin(['MN12688','MP11509','MP7226'])]
  for j,(_,o) in enumerate(m.iterrows()):
   z.plot([o.loo_low,o.loo_high],[j,j],c=navy,lw=3)
   for h,k in enumerate(['beta','dual_beta','both']):z.scatter(o[k],j+.12*(h-1),color=pal[h],label=['原模型','实测','病史与用药'][h] if j==0 else '')
  zero(z);yl(z,m.y.tolist());z.legend();z.set_xlabel('β 与逐人剔除范围')
  b=T('E06check').query("scope=='all' and id in @m.y");zero(w)
  for i,(_,q)in enumerate(b.iterrows()):ci(w,i,q.beta,q.lower,q.upper)
  yl(w,[o.id+' · '+{'12':'R1–R2','23':'R2–R3','13':'R1–R3'}[str(o.gap)]for _,o in b.iterrows()]);w.set_xlabel('斜率及 95% CI')
 if n==17:
  f,z,w=duo('基础疾病共存 · 人数','采样前已有抗菌药物医嘱 · 记录数',7);b=T('fx_H02_coexist').nlargest(12,'n');bars(z,b.set_index(b.condition1+' / '+b.condition2).n)
  b=T('fx_H05_time').pivot(index='drug',columns='round',values='prior');b.index=[dict(zip('aminoglycoside antimycobacterial carbapenem cephalosporin cephalosporin_beta_lactamase_inhibitor glycopeptide imidazole_derivative lincosamide macrolide oxazolidinone penicillin_beta_lactamase_inhibitor polymyxin quinolone sulfonamide_trimethoprim tetracycline unknown'.split(),'氨基糖苷类 抗分枝杆菌药 碳青霉烯类 头孢菌素类 头孢菌素类与β-内酰胺酶抑制剂复方 糖肽类 咪唑衍生物 林可酰胺类 大环内酯类 噁唑烷酮类 青霉素类与β-内酰胺酶抑制剂复方 多黏菌素类 喹诺酮类 磺胺类与甲氧苄啶 四环素类 类别未明'.split()))[i] for i in b.index];im=mesh(w,b,'GnBu');f.colorbar(im,ax=w)
 if n==18:
  f,z,w=duo('可重复匹配的临床检验','重复资料较多的检验项目',7);b=T('all_labs').pivot(index='lab',columns='which',values='people')
  z.scatter(b['any'],b.adjacent,s=30,color=blue,alpha=.45);z.set(xlabel='任意两次配对人数',ylabel='相邻两次配对人数');b=b.nlargest(14,'any');print('labs_used',list(b.index));b.index=['实际碳酸氢根','碱剩余','体温','氯','细胞外液碱剩余','吸入氧浓度','葡萄糖','氧饱和度','二氧化碳分压','氧分压','钾','钠','标准碳酸氢根','校正离子钙'];im=mesh(w,b[['12','23','13','any','adjacent']].rename(columns=dict(zip(['12','23','13','any','adjacent'],['R1–R2','R2–R3','R1–R3','任意两次','相邻两次']))),'Blues');f.colorbar(im,ax=w)

 if n==22:
  f,z,w=duo('总丰度比在界内及界外的更替比例','不同限制下的患者自身对照')
  b=T('bands')
  for i,what in enumerate(['leadnear','leadfar']):
   q=b[b.what==what].drop_duplicates('tol');z.plot(q.tol,q.events/q.valid*100,'o-',c=pal[i],label=['界内','界外'][i])
  z.legend();z.set(xlabel='丰度比上界（下界为倒数）',ylabel='主要贡献菌更替比例 (%)');b=T('audit').query("family=='paired' and y=='lead'");bars(w,b.set_index('test').beta.rename({'primary':'全部可比通路','noOver':'物种归属比例 ≤ 1.0001','highShare':'物种归属比例 0.50–1.0001','multi':'至少两种贡献菌'})*100,green);w.set_xlabel('优势菌更替与保持时的平均差（百分点）')
 if n==23:
  f,z,w=duo('三个时点均有测量的纵向比较','置换检验')
  b=pd.DataFrame(r(35));zero(z)
  for j,o in b.iterrows():
   lo,hi=map(float,o[3].replace('−','-').split(' 至 '));ci(z,j,float(o[2]),lo,hi,pal[j%2])
  yl(z,[s.replace('＋',' · 正离子').replace('−',' · 负离子') for s in b[0].tolist()]);z.tick_params(labelsize=8);z.set_xlabel('调整斜率及 95% CI');p=T('permutation');bars(w,-np.log10(p.set_index(p.x.map({'bc':'菌群组成','fc':'功能谱','tv':'贡献分布'})+' · '+p.y.map({'POS':'正离子','NEG':'负离子'})).p),green);w.set_xlabel('-log₁₀ 置换 P')

 if n==25:
  f,z,w=duo('R1 留痰同日的临床检验与后续局部变化','入院首日血浆蛋白与后续局部变化')
  for zz,nm in [(z,'labs'),(w,'protein')]:
   b=T(nm).dropna(subset=['q']);print('sub',nm,len(b),b.q.min())
   for j,(x,m) in enumerate(b.groupby('test')):zz.scatter(m.people,-np.log10(m.q.clip(lower=1e-30)),s=12,c=pal[j],alpha=.48,label='R1–R'+str(x)[1],rasterized=False)
   zz.legend();zz.set(xlabel='有效患者数',ylabel='-log₁₀ q');zz.axhline(-np.log10(.05),ls='--',color=gray)
 save(f,key)

for n in (15,16,17,18,22,23,25):render(n)

from pathlib import Path as F
exec((F('../P23_R17_20261225_R1')/'plots.py').read_text().split('def ga():')[0])
exec(src('N3').replace('第 6、7 条通路的 24 对新增检出均来自同一文库来源。','第 6、7 条通路在相同的 24 次住院中均由未检出转为检出。'))
from PIL import ImageChops
a=Image.open('../P23_R17_20261225_R1/P23_Q03.png').convert('RGB')
b=Image.open('P23_Q03.png').convert('RGB')
print('Q03 diff',ImageChops.difference(a,b).getbbox())

with zipfile.ZipFile("Plot23.zip","w",8) as out:
 for name in ['S15','S16','S17','S18','S22','S23','S25','P23_Q03']:
  for ext in (['.pdf','_w.png'] if name.startswith('S') else ['.png','.pdf','.svg']):out.write(name+ext)
  im=Image.open(name+'.png').convert('RGB')
  im.thumbnail((940,1080));im.save('audit'+name+'.jpg',quality=90);out.write('audit'+name+'.jpg')

