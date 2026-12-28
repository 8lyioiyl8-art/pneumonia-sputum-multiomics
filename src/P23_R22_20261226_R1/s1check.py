from pathlib import Path as F
import hashlib, os,io,sys,csv
assert os.getenv('SLURM_JOB_ID')
exec(F('../P23_R15_20261225_design/Qbase.py').read_text().split('z=ZipFile(')[0])
h=lambda b:hashlib.sha256(b).hexdigest()
print('JOB',os.getenv('SLURM_JOB_ID'))
v1=ZipFile('../P23_R18_20261225_R1/Tables18.zip').read('V1.xlsx')
assert h(v1)=='a1cdfed3f1883c7c64b719729dbd5cfb7f0f148f0944a01a843931f07089004b'
wb=load_workbook(io.BytesIO(v1),read_only=True,data_only=True)
def read(name):
 data=list(wb[name].values)
 with open('FigS01_'+name+'.tsv','w',encoding='utf-8',newline='') as ff:
  csv.writer(ff,delimiter='\t',lineterminator='\n').writerows(data)
 return data
days=read('S02a_A02')
gaps=read('S02b_02_intervals')
assert days[0]==('rnd','day0','n') and gaps[0]==('gap','days','n')
assert all(type(row[0])==int for row in gaps[1:])
fig,axes=plt.subplots(1,2,figsize=(7.44,7.44*885/2120))
fig.subplots_adjust(left=.078,right=.986,top=.786,bottom=.162,wspace=.265)
clr=['#3A6695','#13807A','#BF582E']
for j,ax in enumerate(axes):
 ax.set_axisbelow(True);ax.yaxis.grid(True,color='#dfe6ea',linewidth=.45)
 ytop=(130,112)[j]; ax.set_ylim(0,ytop)
 ax.set_yticks(range(0,ytop,20))
 ax.set_xlabel(['入院后天数','采样间隔（天）'][j],fontsize=8)
 ax.set_ylabel(['深咳痰份数','标本对数'][j],fontsize=8)
 ax.tick_params(labelsize=7.5,length=2.8)
 ax.spines['left'].set_color('#748795');ax.spines['bottom'].set_color('#748795')
 ax.text(-.15,1.214 if False else 1.218,'ab'[j],fontweight='bold',fontsize=11,transform=ax.transAxes,va='center')
 ax.text(-.052,1.216,['深咳痰采集日期','同次入院内的采样间隔'][j],fontweight='bold',fontsize=9.2,transform=ax.transAxes,va='center')
ax,ax2=axes
ax.set_xticks(range(0,9));ax.set_xlim(-.52,8.52)
ax2.set_xticks(range(2,8));ax2.set_xlim(1.62,7.38)
for i,(lab,co) in enumerate(zip(['R1','R2','R3'],clr)):
 seq=sorted([(x,n)for group,x,n in days[1:] if group==lab])
 assert sum(n for x,n in seq)==[118,115,107][i]
 for k,(x,n) in enumerate(seq):
  shift=0 if x not in (2,5) else (-.177 if lab==('R1' if x==2 else 'R2') else .177)
  ax.bar(x+shift,n,width=(.31 if shift else .52),color=co,label=(lab if k==0 else None),zorder=2)
  ax.annotate(str(n),(x+shift,n),xytext=(0,3),textcoords='offset points',ha='center',va='bottom',fontsize=7.2,color=K)
laced=[]
for i,(pair,co,marker,ttl) in enumerate(zip([12,23,13],clr,['o','s','D'],['R1–R2','R2–R3','R1–R3'])):
 seq=sorted([(x,n)for group,x,n in gaps[1:] if int(group)==pair])
 assert sum(n for x,n in seq)==[112,101,104][i] and len(seq)==[3,4,3][i]
 X,Y=zip(*seq)
 ll=ax2.plot(X,Y,color=co,ls=['-','--','-.'][i],linewidth=1.15,marker=marker,markersize=4.8,mec='white',mew=.55,label=ttl,zorder=2)[0]
 for x,n in zip(ll.get_xdata(),ll.get_ydata()):laced.append((pair,int(x),int(n)))
 for x,n in seq:
  dx,dy={(12,3):(-6,4),(23,3):(6,2),(13,5):(4,6),(23,5):(-6,4),(12,4):(5,4),(23,2):(5,4)}.get((pair,x),(0,4))
  ax2.annotate(str(n),(x,n),xytext=(dx,dy),textcoords='offset points',ha='center',va='bottom',fontsize=7.3,color=co,fontweight='bold',bbox=dict(fc='white',ec='none',alpha=.9,pad=.32),zorder=3)
assert sorted(laced)==sorted(gaps[1:]) and len(ax.patches)==11 and len(ax2.lines)==3
for x in axes:
 x.legend(loc='lower left',bbox_to_anchor=(0,1.036),ncol=3,fontsize=7.5,handlelength=1.65,columnspacing=1.8,handletextpad=.5,borderaxespad=0,frameon=False)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,json_out='FigS01_align.json',axes=list(axes),panel_ids=['a','b'],row_groups=[['a','b']])
for ext in ['png','pdf','svg']:
 fig.savefig('FigS01.'+ext,dpi=400)
plt.close(fig)
im=Image.open('FigS01.png').convert('RGB');print(im.size)
im.thumbnail((1180,570));im.save('previewS1.jpg',quality=94)
print('S1b points',laced,'S1.sha256',h(F('FigS01.png').read_bytes()),flush=True)

