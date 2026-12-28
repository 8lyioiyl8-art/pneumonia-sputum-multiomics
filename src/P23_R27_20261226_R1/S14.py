import shutil,sys,os
from pathlib import Path as F
assert os.getenv('SLURM_JOB_ID')
art=F('../P23_R15_20261225_design')
def src(k):return (art/(k+'.py')).read_text()
for fn in ['audit_panel_alignment.py','P23_O6f_legend.tsv']:shutil.copyfile(art/fn,fn)
exec(src('Qbase').split('pdf=PdfPages')[0])
qaNumbers=[]
def readrows(p):return list(csv.DictReader(open(p,encoding='utf-8-sig'),delimiter='\t'))
def end(name=None,crop=None):
 fig.canvas.draw()
 for j,axes in enumerate(qa):
  labs=list('abcdefghijklmnopqrst')[:len(axes)]
  require_matplotlib_panel_alignment(fig,json_out=no+'_align%d.json'%j,axes=axes,panel_ids=labs,row_groups=[labs])
 name=name or no
 kw={} if crop==None else {'bbox_inches':mpl.transforms.Bbox.from_extents(0,0,520/72,crop/72)}
 for ext in ['png','pdf','svg']:fig.savefig(name+'.'+ext,dpi=400,**kw)
 plt.close(fig)
 im=Image.open(name+'.png').convert('RGB')
 im.thumbnail((920,1250));im.save('view'+name+'.jpg',quality=92)
 print(name,flush=True)
start('S14',209);panel('a',9,12,'通路总丰度相近时，菌种贡献分布的变化')
r=readrows('TV.tsv');axes=[]
for j in [0,1]:
 xx=np.sort([float(t['tv']) for t in r if float(t['lead'])==j])
 aa=ax(40+j*253,51,204,120);axes.append(aa)
 aa.step(xx,np.arange(1,len(xx)+1)*100/len(xx),where='post',color=[T,P][j],lw=1.6)
 aa.set(xlim=(0,1),ylim=(0,100),xlabel='总变差距离 TV',ylabel='累计比例 (%)',xticks=np.arange(6)*.2);aa.axvline(.5,color=G,ls='--')
 mid(140+j*253,34,['首位保持','首位更替'][j]+'    '+format(len(xx),',')+' 次比较',8,[T,P][j],True)
check(axes);end()
