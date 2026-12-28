import shutil,sys,os
from pathlib import Path as F
assert os.getenv('SLURM_JOB_ID')
art=F('../P23_R15_20261225_design')
def src(k):return (art/(k+'.py')).read_text()
for fn in ['audit_panel_alignment.py','P23_O6f_legend.tsv']:shutil.copyfile(art/fn,fn)
exec(src('Qbase').split('pdf=PdfPages')[0])
qaNumbers=[]
def readrows(p):return list(csv.DictReader(open(p,encoding='utf-8-sig'),delimiter='\t'))
q4=src('Q4')
dy=0
start('04',534+dy)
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

# Match the printed subject aliases from S37d using the archived A09 crosswalk.
def tab(name,items):
 with open(name+'.tsv','w',encoding='utf-8-sig',newline='') as out:
  wr=csv.writer(out,delimiter='\t');wr.writerows(items)
def read_a(n):return readrows(base4/(n+'.tsv'))
peopleA={r['patient']:r for r in read_a('A11_people')}
bridge={r['person_old']:r['patient'] for r in read_a('A09_focus')}
assert len(bridge)==len(peopleA)==len(people)==14
recs=[]
for j,old in enumerate(people):
 zrow=peopleA[bridge[old]]
 ab,ba,rt=[int(zrow[t]) for t in ['ABtoCS','CStoAB','returns']]
 xrows=[r for r in ev if r['person']==old]
 assert ab+ba==len(xrows) and ab==sum(q['A']==AB for q in xrows)
 assert rt==len(xrows)-len({q['f'] for q in xrows})
 recs.append(('P%02d'%(j+1),ab,ba,rt,zrow['batch'][:3]))
print(recs,flush=True)
assert sum(r[1]+r[2] for r in recs if r[4]=='第二批')==210
assert sorted(r[3] for r in recs if r[3])==[1,4,5,31]
tab('4c_directions',[['panel','AB_to_CS','CS_to_AB','round_trips','batch']]+recs)
focus=[r for r in read_a('A05_summary') if r['scope']=='focus' and r['rule'] in ['base','joint','all4']]
assert [(int(r['events']),int(r['bidir_paths'])) for r in focus]==[(214,46),(42,7),(1,0)]
tab('4c_restrictions',[list(focus[0])]+[list(r.values()) for r in focus])
r4=get('src_4c_new')
a14={(r['panel'],r['time'],r['species']):float(r['expected']) for r in read_a('A14_panel')}
series={}
for r in r4:
 who='P%02d'%(people.index(r['person'])+1)
 vals4=[float(r[t])*100 for t in ['AB','CS','other']]
 assert abs(sum(vals4)-100)<1e-8
 assert all(abs(q-a14[who,'R'+r['R'],lab])<1e-6 for q,lab in zip(vals4,['AB','CS','other']))
 series.setdefault(who,[]).append([who,'R'+r['R'],*vals4,float(r['total'])*1e6])
assert len(series)==3 and set(series)==set(__import__('os').environ['P23_EXAMPLE_ORDER'].split(','))
tab('4c_shares',[['panel','time','AB_pct','CS_pct','other_pct','total_x1e6']]+[v for who in __import__('os').environ['P23_EXAMPLE_ORDER'].split(',') for v in series[who]])
exec(F('panel.py').read_text())
exec(q4[q4.index("r4=get('src_4c_new')"):].split('end()')[0])
txt(10,522,'自身对照中 19/23 人在优势菌更替时比例较高，配对均差 34.9 个百分点（95% CI 18.4 至 51.5）。',7.1,U,True)
fig.canvas.draw()
for j,axes in enumerate(qa):
 labs=list('abcdefghijklmnopqrst')[:len(axes)]
 require_matplotlib_panel_alignment(fig,json_out='align%d.json'%j,axes=axes,panel_ids=labs,row_groups=[labs])
for tag,kw in [('Fig4c',dict(bbox_inches=mpl.transforms.Bbox.from_extents(0,(h-365-dy)/72,520/72,(h-186)/72))),('Fig4',{})]:
 for ext in ['png','pdf','svg']:
  fig.savefig(tag+'.'+ext,dpi=400,**kw)
 im=Image.open(tag+'.png').convert('RGB')
 im.thumbnail((1530 if tag=='Fig4c' else 1050,1510))
 im.save(tag+'_view.png')
print('PASS',os.environ['SLURM_JOB_ID'],flush=True)

im0=np.asarray(Image.open('../P23_R17_20261225_R1/P23_Q04.png').convert('RGB'))
im1=np.asarray(Image.open('Fig4.png').convert('RGB'))
assert im0.shape==im1.shape
ys,xs=np.where(np.any(im0!=im1,axis=2))
print('Changed bounds in pt:',xs.min()*72/400,ys.min()*72/400,xs.max()*72/400,ys.max()*72/400)
assert xs.max()<236*400/72 and ys.min()>204*400/72 and ys.max()<349*400/72
print('PASS All pixels outside 4c left identical to R17')

