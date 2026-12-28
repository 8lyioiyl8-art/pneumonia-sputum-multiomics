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
def ga():
 old=np.array(Image.open('../P23_R14_20261225_GA_V08/P23_GA_V08.png').convert('RGB'))
 h0,w=old.shape[:2]
 print(old.shape)
 f=plt.figure(figsize=(w/600,h0/600),dpi=600)
 f.figimage(old,xo=0,yo=0,origin='upper',zorder=-2)
 for x,y,b,t,msg,sz in [(701,170,457,40,'菌种对代谢通路贡献的重新分配',27),(701,212,477,30,'主要贡献菌更替的通路平均比例（23 人自身对照）',17.8),(701,346,420,30,'通路总丰度相近  ·  78 人  ·  256 条通路',19.4),(701,417,192,31,'主要贡献菌双向更替',19.5),(701,484,262,28,'代表菌对示例',17.3)]:
  f.add_artist(Rectangle(((x-b/2)/1440,1-(y+t/2)/784),b/1440,t/784,facecolor=np.array(old[int(y*h0/784),int((x-b/2)*w/1440)])/255,edgecolor='none',transform=f.transFigure))
  f.text(x/1440,1-y/784,msg,size=sz*w/1440*72/600,color='#0B2B3D' if y!=212 else '#405f72',weight='bold' if y!=212 else 'normal',ha='center',va='center',fontfamily='WenQuanYi Micro Hei')
 f.savefig('V09.png',dpi=600);plt.close(f)
 im=Image.open('V09.png').convert('RGB')
 delta=(np.asarray(im)!=old).any(2)
 YY,XX=np.where(delta);print('diff pixels bounding',XX.min(),YY.min(),XX.max(),YY.max());assert XX.min()>w*.29 and XX.max()<w*.69 and YY.min()>h0*.17 and YY.max()<h0*.65
 im.save('V09.tif',compression='tiff_lzw',dpi=(600,600));im.resize((1440,784)).save('viewV09.jpg',quality=95)
if not F('viewV09.jpg').exists():ga()
exec(src('Q1').replace('end()', 'plt.close(fig)') if F('viewP23_Q01.jpg').exists() else src('Q1'))
compare={(q['id'],int(q['contrast'])):q for q in readrows('../P23_QC46_20261225_R1/results/comparisons.tsv')}
if not F('viewP23_Q02.jpg').exists():exec(src('Q2').replace('),id0,6.48,K)',"),id0+('†' if id0 in ['MP11346','MN14531','MN11580','MN17585'] else ''),6.48,K)").replace('txt(452,yy,',"txt(426,yy,'*' if float(compare[id0,q['contrast']]['qrepB'])>=.05 else '',7,M,True);txt(452,yy,"))
if not F('viewP23_Q03.jpg').exists():exec(src('N3'))
q4=src('Q4')
start('04',534)
exec(q4[q4.index('spec='):q4.index("print('direct'")])
panel('a',9,12,'主要贡献菌更替的范围')
panel('b',306,12,'首位排名与全部菌种的贡献份额')
base4=F('../P23_SV_20261225_R1/res')
def lookup4(k,name):
 return {r['scope']:r for r in readrows(base4/k) if r[name]=='base'}
d4=lookup4('A05_summary.tsv','rule');dr=lookup4('A12_direction.tsv','subset')
for j,(group,ttl,col4) in enumerate(zip(['any','others','focus'],['全部菌对','其余菌对','指定菌对'],[U,T,O])):
 x=137+j*66;r=d4["other" if group=="others" else group];rr=dr[group]
 mid(x,35,ttl,7.45,col4,True)
 for i,num in enumerate([r['patients'],r['events'],r['paths'],rr['bidir'],rr['different_people'],rr['both_ge2'],r['return_paths'],r['return_people']]):
  y=50+15*i
  if not j:
   if i%2==0:rect(10,y-7,292,14,'#F2F5F7')
   txt(16,y,['涉及患者','更替事件','涉及通路','双向更替通路','不同患者支持反向','双向各 ≥2 人支持','同次住院往返通路','往返涉及患者'][i],7.15,K)
  rect(x-27,y+5,54*int(num)/[78,2517,256,127,103,34,97,28][i],1.45,col4)
  mid(x,y,format(int(num),','),7.4,K,True)
mid(156,175,'其余菌对仅排除鲍曼不动杆菌与纹带棒状杆菌这一对。',6.65,D)
for i,(lab4,nums,col4) in enumerate([('首位保持',[12288,100],S),('首位更替',[1294,1223],S)]):
 y=53+52*i
 txt(316,y,lab4,7.4,K,True)
 txt(495,y,'合计  '+format(sum(nums),','),7.25,D,False,'right')
 width=180*nums[0]/sum(nums)
 rect(316,y+10,width,10,col4);rect(316+width,y+10,180-width,10,U)
 txt(316,y+29,format(nums[0],','),7.5,K,True);txt(496,y+29,format(nums[1],','),7.5,U,True,'right')
key(351,34,'TV < 0.5',S);key(411,34,'TV ≥ 0.5',U)
mid(405,156,'14,905 次比较  ·  98 人  ·  197 对标本',7.05,K,True)
mid(405,175,'TV 为总变差距离，0.5 仅用于描述。',6.55,D)
rule(10,185,510,185)
panel('c',9,198,'指定菌对的全部更替及肽聚糖前体合成Ⅲ通路实例')
for j,(head,num,ex) in enumerate([('相邻时段','214 次','其中 210 次来自第二批'),('同次住院往返','41 次','仅 4 人，1 人贡献 31 次'),('三项限制同时满足','42 次','7 条通路仍有双向更替'),('再要求两端基因组支持','1 次','未见双向更替')]):
 y=227+25*j
 txt(12,y,head,7.15,D);txt(119,y,num,8,U,True,'right');txt(133,y,ex,7,K)
 rule(12,y+10,225,y+10)
txt(12,339,__import__('os').environ['P23_EXAMPLE_LABEL'],7.1,M,True)
exec(q4[q4.index("r4=get('src_4c_new')"):].replace('end()',"""txt(10,522,'自身对照中 19/23 人在优势菌更替时比例较高，配对均差 34.9 个百分点（95% CI 18.4 至 51.5）。',7.1,U,True)
end()"""))
a4s=q4.split("r4=get('src_4c_new')")[0].replace("'04',518","'S22',356").replace('肽聚糖前体合成Ⅲ的主要贡献菌往返更替','不同限制下的更替证据')
elig={(str(int(float(i['person']))),i['f']) for i in readrows('eligible.tsv')}
assert all((r['person'],r['f']) in elig for r in ev)
exec(a4s.replace("fc='#EEF1F4'","fc=('#dbe4ec' if (people[j],names[i]) in elig else '#ffffff')").replace("灰色表示未记录到这两种菌之间的更替。","灰色为可比较但无指定更替，白色为无可比记录。"))
for k,r in enumerate([('限制','事件','双向','往返'),('原定义','214','46','35'),('仅收紧丰度比','106','21','8'),('仅限制首两位差距','107','29','24'),('三项同时满足','42','7','5'),('仅两端基因组支持','7','0','0'),('全部四项','1','0','0')]):
 for xx,word in zip([316,396,443,486],r):mid(xx,220+17*k,word,7.2,T if not k else K,not k)
mid(380,342,'双向和往返列均按通路计。',6.6,D)
end()
start('S14',209);panel('a',9,12,'通路总丰度相近时，菌种贡献份额的变化')
r=readrows('TV.tsv');axes=[]
for j in [0,1]:
 xx=np.sort([float(t['tv']) for t in r if float(t['lead'])==j])
 aa=ax(40+j*253,51,204,120);axes.append(aa)
 aa.step(xx,np.arange(1,len(xx)+1)*100/len(xx),where='post',color=[T,P][j],lw=1.6)
 aa.set(xlim=(0,1),ylim=(0,100),xlabel='总变差距离 TV',ylabel='累计比例 (%)',xticks=np.arange(6)*.2);aa.axvline(.5,color=G,ls='--')
 mid(140+j*253,34,['首位保持','首位更替'][j]+'    '+format(len(xx),',')+' 次比较',8,[T,P][j],True)
check(axes);end()

