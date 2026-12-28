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
R=json.load(open('ref.json'))
def r(i):return R[str(i)][1:]
a,v,ob,A=get(J/'pool.pkl');X,Y,N,tp,ad,sh=get(B/'base.pkl');df,y=get(B/'ph.pkl');bc=get(B/'bc.pkl')
d=get(S/'private_pairs.pkl');l=get(S/'private_long.pkl')
d['gap']=d.gap.astype(str);t=d[d.gap!='13'].dropna(subset=['lead']).copy()
hx,co,firstids=get(B/'fxh2_private.pkl');adm,fr,cm,labs,er,ab,cult=get(B/'clin.pkl')

import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
P=df[df.analysis_set.str.startswith('肺炎')].rename(columns={'admission_id':'adm','patient_id':'pat'}).copy()
P['rnd']=P.analysis_round.map(dict(zip(['第一轮','第二轮','第三轮'],['R1','R2','R3'])))
xx=pd.concat([X,pd.DataFrame(get(B/'brack.pkl')[0]).T]).fillna(0)
rs=['R1','R2','R3'];gaps=['12','23','13'];fv=[i[0]for i in r(14)]
fs=[i[0]for i in r(55) if i[1:3]==['N2','13']]
F=Y.reindex(A.index).dropna()
ss=pd.Series(sh);fn=pd.read_csv(B/'out_functions.tsv',sep='\t').set_index('id').name
def wid(q,u):return q.assign(val=u).pivot(index='adm',columns='rnd',values='val')[rs].dropna()
def wdist(q):
 p=wid(q,q.index)
 return pd.DataFrame({g:np.abs(xx.loc[p['R'+g[0]]].values-xx.loc[p['R'+g[1]]].values).sum(axis=1)/2 for g in gaps},index=p.index)
def seq(q):
 w=wid(q,xx.idxmax(axis=1));w['k']=np.select([(w.R1==w.R2)&(w.R1==w.R3),w.R2==w.R3,w.R1==w.R2,w.R1==w.R3],[0,1,2,3],4)
 return w.sort_values(['k','R1','R2'])
sw=seq(A);num={k:f'E{i+1:03}' for i,k in enumerate(list(sw.index)+[k for k in A.adm.unique() if k not in sw.index])}
t0=d[d.gap!='13'];ll=l.join(t0.adm,on='row',how='inner');same=ll[ll.duplicated(['adm','f'],keep=False)]
u=t0.copy();u[['tv','lead']]=same.groupby('row')[['tv','lead']].mean().reindex(u.index);u['nf']=same.groupby('row').size()
pick=u[u.adm.isin(u.groupby('adm')['switch'].nunique().loc[lambda s:s==2].index)].dropna(subset=['lead'])
paired=pick.pivot(index='adm',columns='switch',values='lead').dropna()
def diff(k):
 w=d.pivot(index='adm',columns='gap',values=k);return w['23']-w['12']
def src(key,x):
 x=pd.DataFrame(x).copy()
 if x.index.name=='adm':x.index=x.index.map(num)
 x.to_csv('src_'+key+'.tsv',sep='\t',index=True)
def out(k,x):
 x.to_csv('ext_'+k+'.tsv',sep='\t',index=False)
def cname(n):return re.sub(r'^([A-Z])[a-z]+ ',r'\1. ',str(n)).replace('_',' ')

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

 if n==1:
  f,z,w=duo('各时点深咳痰的实际日期','同次入院的观察间隔')
  for j,(s,g) in enumerate(zip(rs,gaps)):
   x=T('A02').query('rnd==@s');z.bar(x.day0+.24*(j-1),x.n,width=.24,color=pal[j],label=s)
   b=ext('02_intervals').query('gap=='+g);w.plot(b.days.sort_values(),b.sort_values('days').n,'o-',c=pal[j],label='R'+g[0]+'–R'+g[1])
  for k,title in zip([z,w],['入院后天数','间隔天数']):k.legend();k.set(xlabel=title,ylabel='份数'if k==z else '配对数')
 if n==2:
  f=fig(11,8);z=ax(f,111,'按入院序列排列的检测覆盖');b=pd.DataFrame(index=list(num))
  for s in rs:
   q=A[A.rnd==s];b[s+' 痰液']=q.set_index('adm').day.notna()
   for title,ids in [('同日咽拭子',list(tp)),('功能谱',F.index),('同日检验',labs.index),('首日血浆',get(B/'unifiedP.pkl')[0].i)]:
    b[s+' '+title]=pd.Series(q.index.isin(ids),index=q.adm)
  b=b.fillna(False).astype(float);b.index=b.index.map(num);src(key,b);mesh(z,b,ListedColormap(['#E6ECF2',green]));z.set_yticks(range(0,121,10),b.index[::10]);z.set_ylabel('入院序列')
 if n==3:
  f,z,w=duo('痰液组成距离','咽部组成距离')
  for j,(q,k)in enumerate([(A,z),(P,w)]):
   b=wdist(q)
   for i,h in enumerate(gaps):strip(k,i,b[h],pal[j])
   k.set_xticks(range(3),['R1–R2','R2–R3','R1–R3']);k.set_ylabel('Bray–Curtis 距离')
 if n==4:
  f=fig(15,8);g=f.add_gridspec(2,3)
  for j,q in enumerate([A,P]):
   w=wid(q,q.index).loc[seq(q).index];sel=xx.loc[q.index].mean().nlargest(6).index
   for i,h in enumerate(rs):
    z=ax(f,g[j,i],['痰液','咽部'][j]+' · '+h);b=xx.loc[w[h],sel].copy().reset_index(drop=True);b.columns=[cname(N.get(k,k))for k in sel];b['其他']=1-b.sum(axis=1);src(key+str(j)+h,b);stack(z,b,pal);z.set_ylim(0,len(b));z.set_ylabel('入院序列')
    if not i:z.legend(loc='center left',bbox_to_anchor=(-.57,.5),fontsize=8)
 if n==5:
  f,z,w=duo('同日检出 · 198 对','咽部减痰液的变化差 (log₂)',8)
  b=T('B08').query('q<.05').sort_values('q');m=ext('12_species').set_index('id').loc[b.id,['both','sputum','pharynx','neither']];m.columns=['均有','仅痰液','仅咽部','均无'];stack(z,m,[green,blue,gold,'#DAE1E9']);yl(z,[cname(N.get(str(q),q)) for q in b.id]);z.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,-.07));zero(w)
  for i,(_,o)in enumerate(b.iterrows()):ci(w,i,o.beta,o.lower,o.upper)
  yl(w,[f'R{str(o.gap)[0]}–R{str(o.gap)[1]} · {o.patients}人' for _,o in b.iterrows()])
 if n==6:
  f,z,w=duo('咽部物种与健康参照','咽部功能与健康参照')
  b=T('B06_C05').query("source=='REFERENCE_complete'").loc[lambda d:d.feature_identity.str.startswith('MG_SPECIES|')].dropna(subset=['q']);b['round']=b.hypothesis_id.str.split(':').str[-1].str[:2]
  for i,(zz,m,e) in enumerate([(z,b,'effect'),(w,T('C08healthy'),'beta')]):
   for j,h in enumerate(rs):
    q=m[m['round']==h].dropna(subset=['q']);zz.scatter(q[e],-np.log10(q.q.clip(lower=1e-40)),alpha=.37,c=pal[j],s=8,label=h,rasterized=False)
   zz.legend();zz.axhline(-np.log10(.05),c=gray,ls='--');zz.set(xlabel='患者减健康参照的估计值',ylabel='-log₁₀ q')
 if n==7:
  f,z,w=duo('实测覆盖与混合质控变异','按进样顺序排列的痰液信号')
  for j,(h,(sub,_,e)) in enumerate(get(B/'unifiedM.pkl').items()):
   b=a[a['mode']==h];z.scatter(b.core,b.qc,c=pal[j],s=9,alpha=.5,label=h);q=sub.dropna(subset=['i']).sort_values('order');m=v.loc[q.i,b.index[b.rep]].median(axis=1);w.scatter(q.order,m,s=9,alpha=.5,c=pal[j],label=h);src('S07'+h,pd.DataFrame({'order':q.order.values,'median':m.values}))
  z.set(xlabel='临床标本检出率',ylabel='混合 QC 变异系数');z.axhline(.3,color=gray,ls='--');z.axvline(.5,color=gray,ls='--');w.set(xlabel='进样顺序',ylabel='代表峰中位强度 (log₁₀)');z.legend();w.legend()
 if n==8:
  f,z,w=duo('各时点实测信号中位数 (log₁₀)','有实测值的患者数',8)
  ids=a.loc[[i[0]for i in r(54)]].sort_values('Super_Class').index;b=T('C01')
  for zz,k in [(z,'median'),(w,'people')]:
   m=b.pivot(index='id',columns='rnd',values=k).loc[ids];im=mesh(zz,m,'Blues');f.colorbar(im,ax=zz)
   for i,row in enumerate(m.values):
    for j,v0 in enumerate(row):zz.text(j,i,f'{v0:.2f}'if zz==z else str(int(v0)),ha='center',va='center',color='white'if im.norm(v0)>.55 else navy)
 if n==9:
  f,z,w=duo('痰液 · 556 条通路','咽部 · 556 条通路');m=ext('18_function')
  for k,(zz,site) in enumerate([(z,'痰液'),(w,'咽部')]):
   for j,rr in enumerate(rs):
    b=m[(m.site==site)&(m['round']==rr)];h=np.sort(b.present/b.n);zz.step(h,np.arange(1,len(h)+1),color=pal[j],label=rr)
   zz.set(xlabel='检出比例',ylabel='累积通路数');zz.legend()
 if n==10:
  f=fig(14,5);z=ax(f,111,'R1 与 R3 的通路检出状态 · 每列为同一次入院')
  b=A[A.index.isin(F.index)];q=b[b.rnd!='R2'].assign(idx=lambda h:h.index).pivot(index='adm',columns='rnd',values='idx').dropna()
  m=pd.DataFrame((F.loc[q.R1,fv].values>0).astype(int)+2*(F.loc[q.R3,fv].values>0).astype(int),columns=fv).sort_values(['PWY-5845','PWY-5862']);assert sum((m['PWY-5845']==2)&(m['PWY-5862']==2))==24;src(key,m);mesh(z,m.T,ListedColormap(['#E4ECF1',gold,blue,green]));z.set_xticks([]);z.set_xlabel('102 对痰液    灰色  均无       金色  仅R1       蓝色  仅R3       绿色  均有')
 if n==11:
  f,z,w=duo('R3 相对 R1','按实际天数估计');b=T('B06_C05');b['id']=b.feature_identity.str.split('|',regex=False).str[-1].str.split(':').str[0]
  for j,(zz,lab)in enumerate([(z,'70000002_MAIN'),(w,'70000002_ELAPSED')]):
   m=b[b.source==lab];m=m[m.hypothesis_id.str.contains('R3_minus_R1')] if not j else m
   m=m.set_index('id').reindex(fv);zero(zz);yl(zz,fv)
   for i,(_,o) in enumerate(m.iterrows()):ci(zz,i,o.effect,o.ci_lower,o.ci_upper,pal[j])
   print(lab,m.effect.count());zz.set_xlabel(['丰度差 (log₂)','每日变化 (log₂/天)'][j])
 save(f,key)
def render(n):
 print('START',n);key='S%02d'%n

 if n==1:
  f,z,w=duo('各时点深咳痰的实际日期','同次入院的观察间隔')
  for j,(s,g) in enumerate(zip(rs,gaps)):
   x=T('A02').query('rnd==@s');z.bar(x.day0+.24*(j-1),x.n,width=.24,color=pal[j],label=s)
   b=ext('02_intervals').query('gap==@g');w.plot(b.days.sort_values(),b.sort_values('days').n,'o-',c=pal[j],label='R'+g[0]+'–R'+g[1])
  for k,title in zip([z,w],['入院后天数','间隔天数']):k.legend();k.set(xlabel=title,ylabel='份数'if k==z else '配对数')
 if n==2:
  f=fig(11,8);z=ax(f,111,'按入院序列排列的检测覆盖');b=pd.DataFrame(index=list(num))
  for s in rs:
   q=A[A.rnd==s];b[s+' 痰液']=q.set_index('adm').day.notna()
   for title,ids in [('同日咽拭子',list(tp)),('功能谱',F.index),('同日检验',labs.index),('首日血浆',get(B/'unifiedP.pkl')[0].i)]:
    b[s+' '+title]=pd.Series(q.index.isin(ids),index=q.adm)
  b=b.fillna(False).astype(float);b.index=b.index.map(num);src(key,b);mesh(z,b,ListedColormap(['#E6ECF2',green]));z.set_yticks(range(0,121,10),b.index[::10]);z.set_ylabel('入院序列')
 if n==3:
  f,z,w=duo('痰液组成距离','咽部组成距离')
  for j,(q,k)in enumerate([(A,z),(P,w)]):
   b=wdist(q)
   for i,h in enumerate(gaps):strip(k,i,b[h],pal[j])
   k.set_xticks(range(3),['R1–R2','R2–R3','R1–R3']);k.set_ylabel('Bray–Curtis 距离')
 if n==4:
  f=fig(15,8);g=f.add_gridspec(2,3)
  for j,q in enumerate([A,P]):
   w=wid(q,q.index).loc[seq(q).index];sel=xx.loc[q.index].mean().nlargest(6).index
   for i,h in enumerate(rs):
    z=ax(f,g[j,i],['痰液','咽部'][j]+' · '+h);b=xx.loc[w[h],sel].copy().reset_index(drop=True);b.columns=[cname(N.get(k,k))for k in sel];b['其他']=1-b.sum(axis=1);src(key+str(j)+h,b);stack(z,b,pal);z.set_ylim(0,len(b));z.set_ylabel('入院序列')
    if not i:z.legend(loc='center left',bbox_to_anchor=(-.57,.5),fontsize=8)
 if n==5:
  f,z,w=duo('同日检出 · 198 对','咽部减痰液的变化差 (log₂)',8)
  b=T('B08').query('q<.05').sort_values('q');m=ext('12_species').set_index('id').loc[b.id,['both','sputum','pharynx','neither']];m.columns=['均有','仅痰液','仅咽部','均无'];stack(z,m,[green,blue,gold,'#DAE1E9']);yl(z,[cname(N.get(str(q),q)) for q in b.id]);z.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,-.07));zero(w)
  for i,(_,o)in enumerate(b.iterrows()):ci(w,i,o.beta,o.lower,o.upper)
  yl(w,[f'R{str(o.gap)[0]}–R{str(o.gap)[1]} · {o.patients}人' for _,o in b.iterrows()])
 if n==6:
  f,z,w=duo('咽部物种与健康参照','咽部功能与健康参照')
  b=T('B06_C05').query("source=='REFERENCE_complete'").loc[lambda d:d.feature_identity.str.startswith('MG_SPECIES|')].dropna(subset=['q']);b['round']=b.hypothesis_id.str.split(':').str[-1].str[:2]
  for i,(zz,m,e) in enumerate([(z,b,'effect'),(w,T('C08healthy'),'beta')]):
   for j,h in enumerate(rs):
    q=m[m['round']==h].dropna(subset=['q']);zz.scatter(q[e],-np.log10(q.q.clip(lower=1e-40)),alpha=.37,c=pal[j],s=8,label=h,rasterized=False)
   zz.legend();zz.axhline(-np.log10(.05),c=gray,ls='--');zz.set(xlabel='患者减健康参照的估计值',ylabel='-log₁₀ q')
 if n==7:
  f,z,w=duo('实测覆盖与混合质控变异','按进样顺序排列的痰液信号')
  for j,(h,(sub,_,e)) in enumerate(get(B/'unifiedM.pkl').items()):
   b=a[a['mode']==h];z.scatter(b.core,b.qc,c=pal[j],s=9,alpha=.5,label=h);q=sub.dropna(subset=['i']).sort_values('order');m=v.loc[q.i,b.index[b.rep]].median(axis=1);w.scatter(q.order,m,s=9,alpha=.5,c=pal[j],label=h);src('S07'+h,pd.DataFrame({'order':q.order.values,'median':m.values}))
  z.set(xlabel='临床标本检出率',ylabel='混合 QC 变异系数');z.axhline(.3,color=gray,ls='--');z.axvline(.5,color=gray,ls='--');w.set(xlabel='进样顺序',ylabel='代表峰中位强度 (log₁₀)');z.legend();w.legend()
 if n==8:
  f,z,w=duo('各时点实测信号中位数 (log₁₀)','有实测值的患者数',8)
  ids=a.loc[[i[0]for i in r(54)]].sort_values('Super_Class').index;b=T('C01')
  for zz,k in [(z,'median'),(w,'people')]:
   m=b.pivot(index='id',columns='rnd',values=k).loc[ids];im=mesh(zz,m,'Blues');f.colorbar(im,ax=zz)
   for i,row in enumerate(m.values):
    for j,v0 in enumerate(row):zz.text(j,i,f'{v0:.2f}'if zz==z else str(int(v0)),ha='center',va='center',color='white'if im.norm(v0)>.55 else navy)
 if n==9:
  f,z,w=duo('痰液 · 556 条通路','咽部 · 556 条通路');m=ext('18_function')
  for k,(zz,site) in enumerate([(z,'痰液'),(w,'咽部')]):
   for j,rr in enumerate(rs):
    b=m[(m.site==site)&(m['round']==rr)];h=np.sort(b.present/b.n);zz.step(h,np.arange(1,len(h)+1),color=pal[j],label=rr)
   zz.set(xlabel='检出比例',ylabel='累积通路数');zz.legend()
 if n==10:
  f=fig(14,5);z=ax(f,111,'R1 与 R3 的通路检出状态 · 每列为同一次入院')
  b=A[A.index.isin(F.index)];q=b[b.rnd!='R2'].assign(idx=lambda h:h.index).pivot(index='adm',columns='rnd',values='idx').dropna()
  m=pd.DataFrame((F.loc[q.R1,fv].values>0).astype(int)+2*(F.loc[q.R3,fv].values>0).astype(int),columns=fv).sort_values(['PWY-5845','PWY-5862']);assert sum((m['PWY-5845']==2)&(m['PWY-5862']==2))==24;src(key,m);mesh(z,m.T,ListedColormap(['#E4ECF1',gold,blue,green]));z.set_xticks([]);z.set_xlabel('102 对痰液    灰色  均无       金色  仅R1       蓝色  仅R3       绿色  均有')
 if n==11:
  f,z,w=duo('R3 相对 R1','按实际天数估计');b=T('B06_C05');b['id']=b.feature_identity.str.split('|',regex=False).str[-1].str.split(':').str[0]
  for j,(zz,lab)in enumerate([(z,'70000002_MAIN'),(w,'70000002_ELAPSED')]):
   m=b[b.source==lab];m=m[m.hypothesis_id.str.contains('R3_minus_R1')] if not j else m
   m=m.set_index('id').reindex(fv);zero(zz);yl(zz,fv)
   for i,(_,o) in enumerate(m.iterrows()):ci(zz,i,o.effect,o.ci_lower,o.ci_upper,pal[j])
   print(lab,m.effect.count());zz.set_xlabel(['丰度差 (log₂)','每日变化 (log₂/天)'][j])
 save(f,key)
for n in range(1,12):safe(lambda:render(n))

def render(n):
 print('START',n);key='S%02d'%n

 if n==12:
  f,z,w=duo('功能分层记录与基因组支持','合格 MAG 支持 · 按通路汇总')
  b=T('D07');z.scatter(b.native,b.sharedQC,c=blue,alpha=.15,s=10,rasterized=False);z.set(xlabel='分层文库数',ylabel='合格 MAG 支持文库数')
  bars(w,b.groupby('function').sharedQC.sum().nlargest(12),green);w.set_xlabel('物种与文库组合数')
 if n==13:
  f=fig(13,7);z=ax(f,111,'物种、通路与同文库功能家族');z.axis('off');p=T('D07').query("function in @fs and sharedQC>0");q=T('rr_D07');qq=q[q.y.isin(fs)];names=p.groupby('species').sharedQC.sum().nlargest(10).index;src(key,p[p.species.isin(names)].reset_index(drop=True))
  for j,h in enumerate(fs):
   z.scatter(.72,j*2.25,s=230,marker='s',color=green,zorder=5);z.text(.75,j*2.25,h,va='center')
   for i,o in enumerate(names):
    m=p[(p.species==o)&(p.function==h)];u0=qq[(qq.name_x==o)&(qq.y==h)]
    if len(m):z.plot([.25,.72],[i,j*2.25],c=gray,lw=.5+np.sqrt(m.sharedQC.max())/2)
    if len(u0):z.plot([.25,.72],[i,j*2.25],c=red if u0.beta.iloc[0]>0 else blue,ls='--',lw=2)
  for i,o in enumerate(names):z.scatter(.25,i,s=150,c=blue,zorder=4);z.text(.22,i,cname(o),ha='right',va='center')
  z.set_xlim(-.15,1.16)
 if n==14:
  f,z,w=duo('有效贡献物种数','最大贡献份额');b=T('D06levels')
  for i,h in enumerate(fs):
   for zz,k in [(z,'mean_N2'),(w,'median_top')]:zz.plot(rs,b[b.function==h].set_index('rnd').loc[rs,k],marker='o',color=pal[i],label=h)
  z.set_ylabel('均值');w.set_ylabel('份额中位数');w.legend(loc='upper left',bbox_to_anchor=(1,1))
 if n==15:
  f,z,w=duo('由特征至代表峰','反应与化合物注释');m=T('rr_E01_features');b=pd.DataFrame({k:[len(b),int(b.ok.sum()),int(b.rep.sum())]for k,b in a.groupby('mode')},index=['全部特征','合格峰','代表峰']);b.plot.bar(ax=z,color=[green,blue],rot=0);z.set_ylabel('峰数');bars(w,m.classification.fillna('unclassified').value_counts(),green);w.set_xlabel('质谱特征数')
 if n==16:
  f,z,w=duo('同次入院内的关联','两轮改变量的关联');m=T('checked').query("family=='E03' and mode=='within' and q<.05").drop_duplicates(['x','y']);print('E03',m.shape)
  if len(m)!=3:m=m[m.y.isin(['MN12688','MP11509','MP7226'])]
  for j,(_,o) in enumerate(m.iterrows()):
   z.plot([o.loo_low,o.loo_high],[j,j],c=navy,lw=3)
   for h,k in enumerate(['beta','dual_beta','both']):z.scatter(o[k],j+.12*(h-1),color=pal[h],label=['原模型','实测','病史与用药'][h] if j==0 else '')
  zero(z);yl(z,m.y.tolist());z.legend();z.set_xlabel('β 与逐人剔除范围')
  b=T('E06check').query("scope=='all' and id in @m.y");zero(w)
  for i,(_,q)in enumerate(b.iterrows()):ci(w,i,q.beta,q.lower,q.upper)
  yl(w,[o.id+' · '+str(o.gap)for _,o in b.iterrows()]);w.set_xlabel('斜率及 95% CI')
 if n==17:
  f,z,w=duo('基础疾病共存 · 人数','各时点开始前已有用药 · 记录数',7);b=T('fx_H02_coexist').nlargest(12,'n');bars(z,b.set_index(b.condition1+' / '+b.condition2).n)
  b=T('fx_H05_time').pivot(index='drug',columns='round',values='prior');b.index=[i.replace('_beta_lactamase_inhibitor',' + BLI')for i in b.index];im=mesh(w,b,'GnBu');f.colorbar(im,ax=w)
 if n==18:
  f,z,w=duo('可重复匹配的临床检验','重复资料较多的检验项目',7);b=T('all_labs').pivot(index='lab',columns='which',values='people')
  z.scatter(b['any'],b.adjacent,s=30,color=blue,alpha=.45);z.set(xlabel='任意两轮人数',ylabel='相邻两轮人数');b=b.nlargest(14,'any');b.index=[i.split('|')[0][:28]+' '+str(j) for j,i in enumerate(b.index,1)];im=mesh(w,b[['12','23','13','any','adjacent']],'Blues');f.colorbar(im,ax=w)
 if n==19:
  f,z,w=duo('首日蛋白质检测覆盖','通路与蛋白同时检出范围');b=T('P05');z.hist(b.n_obs,bins=35,color=blue);z.set(xlabel='蛋白实测次数',ylabel='蛋白数');b=T('rr_H10a');w.scatter(b.real_positive,b.original,s=9,c=green,alpha=.45,rasterized=False);w.set(xlabel='两者均检出的人数',ylabel='原模型斜率')
 if n==20:
  f,z,w=duo('同期关联','患者内关联');b=T('overlap')
  for k,(m,zz) in enumerate([('first',z),('within',w)]):
   c=b[b.layer==m];p=c[['people','admissions','same_sample','all_observed']].quantile([.25,.5,.75]);src('S20'+m,p)
   for j,h in enumerate(p):ci(zz,j,p.at[.5,h],p.at[.25,h],p.at[.75,h],pal[k])
   yl(zz,['共有患者','相同入院','相同痰液','共同实测']);zz.set_xlabel('每对关联的中位数与四分位范围')
 if n==21:
  f,z,w=duo('R1 至 R2 更替 · 13 人','R2 至 R3 更替 · 10 人')
  for i,zz in enumerate([z,w]):
   q=paired.loc[sw[sw.k==i+1].index];line(zz,q,['保持','更替'],100,pal[i]);zz.set_ylim(-2,102);zz.set_ylabel('主要贡献菌更替比例 (%)')
 if n==22:
  f,z,w=duo('同一总丰度范围的两种更替指标','自身比较与分层异常复核')
  b=T('bands')
  for i,what in enumerate(['leadnear','leadfar']):
   q=b[b.what==what].drop_duplicates('tol');z.plot(q.tol,q.events/q.valid*100,'o-',c=pal[i],label=['界内','界外'][i])
  z.legend();z.set(xlabel='丰度比上界（下界为倒数）',ylabel='主要贡献菌更替比例 (%)');b=T('audit').query("family=='paired' and y=='lead'");bars(w,b.set_index('test').beta*100,green);w.set_xlabel('同人更替与保持的平均差（百分点）')
 if n==23:
  f,z,w=duo('三个时点的敏感性分析','置换检验')
  b=pd.DataFrame(r(35));zero(z)
  for j,o in b.iterrows():
   lo,hi=map(float,o[3].replace('−','-').split(' 至 '));ci(z,j,float(o[2]),lo,hi,pal[j%2])
  yl(z,b[0].tolist());z.tick_params(labelsize=8);z.set_xlabel('调整斜率及 95% CI');p=T('permutation');bars(w,-np.log10(p.set_index(p.x+' × '+p.y).p),green);w.set_xlabel('-log₁₀ 置换 P')
 if n==24:
  f,z,w=duo('两组群落组成距离的重叠','相邻时点与代谢谱距离')
  for i in range(2):
   m=d[(d['switch']==i)&(d.gap!='13')];z.hist(m.bc,bins=np.linspace(0,1,16),color=pal[i],alpha=.55,label=['保持','更替'][i]);w.scatter(m.bc,m.POS,c=pal[i],s=18,alpha=.6)
  z.legend();z.set(xlabel='Bray–Curtis 距离',ylabel='配对数');w.set(xlabel='Bray–Curtis 距离',ylabel='正离子代谢谱距离')
 if n==25:
  f,z,w=duo('首日临床检验与其后局部变化','首日血浆蛋白与其后局部变化')
  for zz,nm in [(z,'labs'),(w,'protein')]:
   b=T(nm).dropna(subset=['q']);print('sub',nm,len(b),b.q.min())
   for j,(x,m) in enumerate(b.groupby('test')):zz.scatter(m.people,-np.log10(m.q.clip(lower=1e-30)),s=12,c=pal[j],alpha=.48,label='R1–R'+str(x)[1],rasterized=False)
   zz.legend();zz.set(xlabel='有效患者数',ylabel='-log₁₀ q');zz.axhline(-np.log10(.05),ls='--',color=gray)
 save(f,key)
for n in range(12,20):safe(lambda:render(n))

def render(n):
 print('START',n);key='S%02d'%n

 if n==12:
  f,z,w=duo('功能分层记录与基因组支持','合格 MAG 支持 · 按通路汇总')
  b=T('D07');z.scatter(b.native,b.sharedQC,c=blue,alpha=.15,s=10,rasterized=False);z.set(xlabel='分层文库数',ylabel='合格 MAG 支持文库数')
  bars(w,b.groupby('function').sharedQC.sum().nlargest(12),green);w.set_xlabel('物种与文库组合数')
 if n==13:
  f=fig(13,7);z=ax(f,111,'物种、通路与同文库功能家族');z.axis('off');p=T('D07').query("function in @fs and sharedQC>0");q=T('rr_D07');qq=q[q.y.isin(fs)];names=p.groupby('species').sharedQC.sum().nlargest(10).index;src(key,p[p.species.isin(names)].reset_index(drop=True))
  for j,h in enumerate(fs):
   z.scatter(.72,j*2.25,s=230,marker='s',color=green,zorder=5);z.text(.75,j*2.25,h,va='center')
   for i,o in enumerate(names):
    m=p[(p.species==o)&(p.function==h)];u0=qq[(qq.name_x==o)&(qq.y==h)]
    if len(m):z.plot([.25,.72],[i,j*2.25],c=gray,lw=.5+np.sqrt(m.sharedQC.max())/2)
    if len(u0):z.plot([.25,.72],[i,j*2.25],c=red if u0.beta.iloc[0]>0 else blue,ls='--',lw=2)
  for i,o in enumerate(names):z.scatter(.25,i,s=150,c=blue,zorder=4);z.text(.22,i,cname(o),ha='right',va='center')
  z.set_xlim(-.15,1.16)
 if n==14:
  f,z,w=duo('有效贡献物种数','最大贡献份额');b=T('D06levels')
  for i,h in enumerate(fs):
   for zz,k in [(z,'mean_N2'),(w,'median_top')]:zz.plot(rs,b[b.function==h].set_index('rnd').loc[rs,k],marker='o',color=pal[i],label=h)
  z.set_ylabel('均值');w.set_ylabel('份额中位数');w.legend(loc='upper left',bbox_to_anchor=(1,1))
 if n==15:
  f,z,w=duo('由特征至代表峰','反应与化合物注释');m=T('rr_E01_features');b=pd.DataFrame({k:[len(b),int(b.ok.sum()),int(b.rep.sum())]for k,b in a.groupby('mode')},index=['全部特征','合格峰','代表峰']);b.plot.bar(ax=z,color=[green,blue],rot=0);z.set_ylabel('峰数');bars(w,m.classification.fillna('unclassified').value_counts(),green);w.set_xlabel('质谱特征数')
 if n==16:
  f,z,w=duo('同次入院内的关联','两轮改变量的关联');m=T('checked').query("family=='E03' and mode=='within' and q<.05").drop_duplicates(['x','y']);print('E03',m.shape)
  if len(m)!=3:m=m[m.y.isin(['MN12688','MP11509','MP7226'])]
  for j,(_,o) in enumerate(m.iterrows()):
   z.plot([o.loo_low,o.loo_high],[j,j],c=navy,lw=3)
   for h,k in enumerate(['beta','dual_beta','both']):z.scatter(o[k],j+.12*(h-1),color=pal[h],label=['原模型','实测','病史与用药'][h] if j==0 else '')
  zero(z);yl(z,m.y.tolist());z.legend();z.set_xlabel('β 与逐人剔除范围')
  b=T('E06check').query("scope=='all' and id in @m.y");zero(w)
  for i,(_,q)in enumerate(b.iterrows()):ci(w,i,q.beta,q.lower,q.upper)
  yl(w,[o.id+' · '+str(o.gap)for _,o in b.iterrows()]);w.set_xlabel('斜率及 95% CI')
 if n==17:
  f,z,w=duo('基础疾病共存 · 人数','各时点开始前已有用药 · 记录数',7);b=T('fx_H02_coexist').nlargest(12,'n');bars(z,b.set_index(b.condition1+' / '+b.condition2).n)
  b=T('fx_H05_time').pivot(index='drug',columns='round',values='prior');b.index=[i.replace('_beta_lactamase_inhibitor',' + BLI')for i in b.index];im=mesh(w,b,'GnBu');f.colorbar(im,ax=w)
 if n==18:
  f,z,w=duo('可重复匹配的临床检验','重复资料较多的检验项目',7);b=T('all_labs').pivot(index='lab',columns='which',values='people')
  z.scatter(b['any'],b.adjacent,s=30,color=blue,alpha=.45);z.set(xlabel='任意两轮人数',ylabel='相邻两轮人数');b=b.nlargest(14,'any');b.index=[i.split('|')[0][:28]+' '+str(j) for j,i in enumerate(b.index,1)];im=mesh(w,b[['12','23','13','any','adjacent']],'Blues');f.colorbar(im,ax=w)
 if n==19:
  f,z,w=duo('首日蛋白质检测覆盖','通路与蛋白同时检出范围');b=T('P05');z.hist(b.n_obs,bins=35,color=blue);z.set(xlabel='蛋白实测次数',ylabel='蛋白数');b=T('rr_H10a');w.scatter(b.real_positive,b.original,s=9,c=green,alpha=.45,rasterized=False);w.set(xlabel='两者均检出的人数',ylabel='原模型斜率')
 if n==20:
  f,z,w=duo('同期关联','患者内关联');import csv,gzip,collections,statistics
  counts=collections.defaultdict(collections.Counter)
  edges=T('edges').set_index('edge');integ={str(i) for i,o in edges.iterrows() if any(str(o.right).endswith(k) for k in ['MP8544','O60331','MP11509','GLCMANNANAUT-PWY'])}
  with gzip.open(J/'out_overlap.tsv.gz','rt')as stream:
   for row in csv.reader(stream,delimiter='\t'):
    if row[3] not in ['first','within']:continue
    if row[1] in integ and row[2] in integ and (row[6]=='209' or row[7]=='60') and row[0] in ['species:68892','peak:MP8544','metabolite:MP8544']:print('net',row[:15])
    for j in range(4):counts[row[3],j][int(row[4+j])]+=1
  def summ(m,j):
   c=counts[m,j];a0=sorted(c);return [next(i for i in a0 if sum(c[k]for k in a0 if k<=i)>=sum(c.values())*h)for h in [.25,.5,.75]]
  for k,(m,zz) in enumerate([('first',z),('within',w)]):
   p=pd.DataFrame({name:summ(m,j)for j,name in enumerate(['people','admissions','same_sample','all_observed'])},index=[.25,.5,.75]);src('S20'+m,p)
   for j,h in enumerate(p):ci(zz,j,p.at[.5,h],p.at[.25,h],p.at[.75,h],pal[k])
   yl(zz,['共有患者','相同入院','相同痰液','共同实测']);zz.set_xlabel('每对关联的中位数与四分位范围')
 if n==21:
  f,z,w=duo('R1 至 R2 更替 · 13 人','R2 至 R3 更替 · 10 人')
  for i,zz in enumerate([z,w]):
   q=paired.loc[sw[sw.k==i+1].index];line(zz,q,['保持','更替'],100,pal[i]);zz.set_ylim(-2,102);zz.set_ylabel('主要贡献菌更替比例 (%)')
 if n==22:
  f,z,w=duo('同一总丰度范围的两种更替指标','自身比较与分层异常复核')
  b=T('bands')
  for i,what in enumerate(['leadnear','leadfar']):
   q=b[b.what==what].drop_duplicates('tol');z.plot(q.tol,q.events/q.valid*100,'o-',c=pal[i],label=['界内','界外'][i])
  z.legend();z.set(xlabel='丰度比上界（下界为倒数）',ylabel='主要贡献菌更替比例 (%)');b=T('audit').query("family=='paired' and y=='lead'");bars(w,b.set_index('test').beta*100,green);w.set_xlabel('同人更替与保持的平均差（百分点）')
 if n==23:
  f,z,w=duo('三个时点的敏感性分析','置换检验')
  b=pd.DataFrame(r(35));zero(z)
  for j,o in b.iterrows():
   lo,hi=map(float,o[3].replace('−','-').split(' 至 '));ci(z,j,float(o[2]),lo,hi,pal[j%2])
  yl(z,b[0].tolist());z.tick_params(labelsize=8);z.set_xlabel('调整斜率及 95% CI');p=T('permutation');bars(w,-np.log10(p.set_index(p.x+' × '+p.y).p),green);w.set_xlabel('-log₁₀ 置换 P')
 if n==24:
  f,z,w=duo('两组群落组成距离的重叠','相邻时点与代谢谱距离')
  for i in range(2):
   m=d[(d['switch']==i)&(d.gap!='13')];z.hist(m.bc,bins=np.linspace(0,1,16),color=pal[i],alpha=.55,label=['保持','更替'][i]);w.scatter(m.bc,m.POS,c=pal[i],s=18,alpha=.6)
  z.legend();z.set(xlabel='Bray–Curtis 距离',ylabel='配对数');w.set(xlabel='Bray–Curtis 距离',ylabel='正离子代谢谱距离')
 if n==25:
  f,z,w=duo('首日临床检验与其后局部变化','首日血浆蛋白与其后局部变化')
  for zz,nm in [(z,'labs'),(w,'protein')]:
   b=T(nm).dropna(subset=['q']);print('sub',nm,len(b),b.q.min())
   for j,(x,m) in enumerate(b.groupby('test')):zz.scatter(m.people,-np.log10(m.q.clip(lower=1e-30)),s=12,c=pal[j],alpha=.48,label='R1–R'+str(x)[1],rasterized=False)
   zz.legend();zz.set(xlabel='有效患者数',ylabel='-log₁₀ q');zz.axhline(-np.log10(.05),ls='--',color=gray)
 save(f,key)
for n in range(20,26):safe(lambda:render(n))

assert all(Path('S%02d.pdf'%i).exists()for i in range(1,26))
