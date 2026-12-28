start('02',492)
panel('a',9,12,'1,301 个代表峰的化学类别与离子模式')
cl=get('src_2a');assert len(cl)==6
assert sum(col(cl,'POS'))==632 and sum(col(cl,'NEG'))==669
a=ax(8,24,228,141,True)
a.text(4,5,'离子模式',ha='left',va='center',color=D,size=6.45)
a.text(111,5,'化学类别及代表峰数',ha='left',va='center',color=D,size=6.45)
a.text(226,5,'条长为类内占比',ha='right',va='center',color=D,size=6.3)
scl=64/1301
ypos=[27,27+632*scl+26]
cc2=['#097d76','#7956a4']
for j,(tag,c,n) in enumerate([('正离子',cc2[0],632),('负离子',cc2[1],669)]):
 y0=ypos[j];y=y0+scl*n/2
 a.add_patch(Rectangle((30,y0),3.5,scl*n,fc=c,ec='none'))
 a.text(25,y-5,tag,color=c,weight='bold',size=7.15,ha='right',va='center')
 a.text(25,y+5,str(n),color=c,size=8.6,weight='bold',ha='right',va='center')
for j,lab in enumerate(['有机酸及其衍生物','脂质及类脂分子','有机杂环化合物','苯类化合物','有机氧化合物','其他及未分类']):
 pp,nn=[int(cl[j][tag]) for tag in ['POS','NEG']]
 cy=23+j*21.1;xx=111;ye=cy-(pp+nn)*scl/2
 for k,(c,n) in enumerate(zip(cc2,[pp,nn])):
  dy=n*scl
  ribbon(a,33.5,ypos[k]+.11,ypos[k]+dy-.11,101,ye+.11,ye+dy-.11,c,.46)
  a.add_patch(Rectangle((101,ye),3.2,dy,fc=c,ec='none'))
  ypos[k]+=dy;ye+=dy
  ww=115*n/(pp+nn)
  a.add_patch(Rectangle((xx+.15,cy-.5),ww-.3,9.4,fc=c,ec='none'))
  a.text(xx+ww/2,cy+4.2,str(n),ha='center',va='center',color='white',size=6.5,weight='bold')
  xx+=ww
 a.text(111,cy-5.4,lab+'   ·   '+str(pp+nn),va='center',color=K,size=6.85,weight='bold')
panel('b',245,12,'调整后峰信号比及 95% CI')
r=[q for q in vals('S17d_C03loo') if q['set']=='all' and q['rep'] and q['qrep']<.05]
print('2b',len(r),flush=True);assert len(r)==28
byid=get('src_2pattern');ids=[q['id'] for q in byid]
counts={q['id']:q['measured'] for q in vals('S17b_C04')}
a=ax(301,47,125,252);a.axvline(1,lw=.6,color=D,ls=(0,(3,2)))
colors2=[T,P,O];marks2=['s','D','o'];dark2=['#087770','#735093','#b54b16']
for j in range(3):
 x=270+55*j
 fig.add_artist(Line2D([x/520],[1-28/h],marker=marks2[j],color=colors2[j],ms=4.8,mew=0,transform=fig.transFigure))
 txt(x+6,28,['R2 / R1','R3 / R2','R3 / R1'][j],6.6,K)
mid(273,40,'代表峰',6.35,D,True)
mid(364,40,'调整后峰信号比',6.35,D,True)
mid(468,40,'比值 [95% CI]',6.35,D,True)
line=0;yt=[];names2=[]
assert len(ids)==22
for j,id0 in enumerate(ids):
 sub=sorted([q for q in r if q['id']==id0],key=lambda q:[12,23,13].index(q['contrast']))
 assert sub
 if j%2==0:rect(250,47+9*line,259,9*len(sub),'#f0f4f6')
 mid(273,47+9*(line+len(sub)*.5),id0,6.48,K)
 for g,q in enumerate(sub):
  k=[12,23,13].index(q['contrast']);b0,l0,u0=[float(q['ratio_'+z0]) for z0 in ['beta','lower','upper']]
  assert l0<=b0<=u0
  ci(a,line,b0,l0,u0,colors2[k],marks2[k])
  yy=47+9*(line+.5)
  txt(452,yy,'%.2f'%b0,6.45,dark2[k],True,'right')
  txt(455,yy,'[%.2f, %.2f]'%(l0,u0),6.35,D)
  qaNumbers.append(['2b','S17d_C03loo',id0,str(q['contrast']),'',b0,l0,u0])
  line+=1
assert line==28
a.patch.set_alpha(0);a.set_zorder(2)
assert len(a.collections)==28 and len(a.lines)==29
a.set_xscale('log');a.set(ylim=(27.5,-.5),yticks=[]);a.spines['left'].set_visible(False)
lo,hi=a.get_xlim()
xs=[x for x in [.25,.5,1,2,4,8,16] if lo<=x<=hi];a.set_xticks(xs,[str(x) for x in xs]);a.minorticks_off()
panel('c',9,177,'三时点均实测的住院过程')
id0='MN14988'
rows=[np.array([float(q[t]) for t in rs]) for q in get('src_2cMN14988') if all(q[t] for t in rs)]
axs=[]
for j,(s,ab,n,c) in enumerate(zip(['先降后升','持续升高','持续降低','先升后降'],[(-1,1),(1,1),(-1,-1),(1,-1)],[34,23,19,3],[T,B,M,P])):
 dat=[q for q in rows if tuple(np.sign(np.diff(q)))==ab];assert len(dat)==n
 x=31+55*j;a=ax(x,214,46,78);axs.append(a)
 for q in dat:a.plot([1,2,3],q,color=c,alpha=.39 if n>4 else .85,lw=.65,marker='o',ms=1.9)
 a.set(ylim=(3.9,6.8),xticks=[1,2,3],xticklabels=rs,yticks=[4,5,6]);grid(a);a.tick_params(axis='x',labelsize=5.75)
 if j:a.set_yticklabels([]);a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
 else:a.set_ylabel('log₁₀ 峰信号')
 mid(x+23,202,s+'  '+str(n),6.6,c,True)
check(axs);txt(23,189,'MN14988  ·  79 次住院',7,D)
panel('d',9,325,'代表峰的实测信号分布');panel('e',262,325,'22 个差异峰的变化过程')
rg=[]
for j,(id0,label0) in enumerate([('MP11126','8-HETrE'),('MP12347','14-HDoHE'),('MN9894','N-十一酰甘氨酸')]):
 x=30+j*78;mid(x+29,345,label0,6.85,K,True);mid(x+29,356,id0,6.4,D)
 dat=get('src_2c'+id0)
 a=ax(x,369,55,83);rg.append(a)
 vals0=[[float(q[k]) for q in dat if q[k]!=''] for k in rs];strip(a,vals0,[S,T,U],.55)
 a.set(xticks=range(3),xticklabels=rs);a.tick_params(labelsize=6.1);a.locator_params(axis='y',nbins=3);grid(a)
 if j==0:a.set_ylabel('log₁₀ 峰信号')
check(rg)
for j,(c,s) in enumerate(zip([T,B,M,P,G],['先降后升','持续升高','持续降低','先升后降','持平'])):key(270+49*j,345,s,c,6.2)
for j,q in enumerate(byid):
 x=264+(j//11)*126;y=359+10.3*(j%11);txt(x,y,q['id'],6,D)
 xo=x+33
 for tag,c in zip(['R2最低','持续升高','持续降低','R2最高','持平'],[T,B,M,P,G]):
  w=float(q[tag])*.733;rect(xo,y-3.8,w,7.6,c);xo+=w
 txt(x+119,y,str(counts[q['id']]),6,D,False,'right')
txt(9,483,'b  仅显示通过多重校正的 28 项比较。d  名称为候选注释。e  每行合计 100%，行末为各峰三个时点均有实测值的住院次数。',6.65,D)
end()