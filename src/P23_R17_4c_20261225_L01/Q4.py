start('04',518)
panel('a',9,12,'60 条通路中两种主要贡献菌的 214 次更替')
key(243,12,'鲍曼不动杆菌转为纹带棒状杆菌',O,6.6);key(379,12,'纹带棒状杆菌转为鲍曼不动杆菌',T,6.6)
spec=get('S37i')
ev=[r for r in get('S37d') if {r['A'],r['B']}=={AB,CS} and r['gap'] in ('12','23')]
print('4d',len(ev),len(set(r['person'] for r in ev)),len(set(r['f'] for r in ev)),flush=True)
assert len(ev)==214 and len(set(r['person'] for r in ev))==14
paths=sorted(spec,key=lambda r:(-int(r['return_episodes']),-min(int(r['AB']),int(r['BA'])),-int(r['events']),r['path']))
names=[q['path'] for q in paths];people=sorted(set(r['person'] for r in ev),key=lambda u:(-sum(1 for r in ev if r['person']==u),str(u)))
mat=defaultdict(list)
for r in ev:mat[(names.index(r['f']),people.index(r['person']))].append(r)
for rec in spec:
 rows=[r for r in ev if r['f']==rec['path']]
 assert len(rows)==int(rec['events'])
 assert len({r['person'] for r in rows if r['A']==AB})==int(rec['AB'])
 assert len({r['person'] for r in rows if r['A']==CS})==int(rec['BA'])
print('direct',[(len(set(r['episode'] for r in rv)),len(rv)) for rv in mat.values() if len(set(r['episode'] for r in rv))>1][:3]);a=ax(55,38,448,135,True)
a.set(xlim=(-.5,60.9),ylim=(14.5,-4.5))
for k,l,u,s0,c in [(0,0,35,'同次住院内往返更替   35',P),(1,35,46,'其他双向   11',U),(2,46,60,'仅见单向   14',D)]:
 first=l+k*.63;last=u-1+k*.63
 a.plot([first-.4,last+.4],[-5,-5],lw=1.35,color=c,clip_on=False)
 a.text((first+last)/2,-6.18,s0,color=c,weight='bold',ha='center',va='center',size=7.3)
 for i in range(l,u):
  x=i+k*.63
  a.bar(x,-.34*int(paths[i]['events']),width=.78,color=c,bottom=-.9)
  for j in range(14):
   rows=mat[i,j];y=j
   a.add_patch(Rectangle((x-.455,y-.445),.91,.89,ec='none',fc='#EEF1F4'))
   for b,r in enumerate(sorted(rows,key=lambda r:r['gap'])):
    a.add_patch(Rectangle((x-.455,y-.445+b*.89/len(rows)),.91,.89/len(rows),fc=O if r['B']==CS else T,ec='white',lw=.13))
for i in range(14):a.text(-1.05,i,'P%02d'%(i+1),ha='right',va='center',size=5.5)
for cnt in [0,5,10]:a.text(-1,-.9-.34*cnt,str(cnt),va='center',ha='right',size=5.65)
txt(23,48,'次数',6.55,K,False,'center',False,90)
txt(14,115,'患者（14 人）',7.1,K,False,'center',False,90)
mid(266,177,'每列一条通路，格内按时间自上而下区分更替方向。灰色表示未记录到这两种菌之间的更替。',6.6,D)
panel('b',9,197,'代表性通路的更替方向');panel('c',252,197,'肽聚糖前体合成Ⅲ的主要贡献菌往返更替')
labels=['肽聚糖前体合成Ⅲ','丝氨酸与甘氨酸合成Ⅰ','腺苷酸从头合成Ⅰ','苏氨酸合成','色氨酸合成']
a=ax(98,227,111,91);a.set(xlim=(-8,5),ylim=(4.6,-.6),yticks=range(5),yticklabels=labels,xticks=[-6,-4,-2,0,2,4],xticklabels=[6,4,2,0,2,4],xlabel='涉及人数');a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
a.axvline(0,color=K,lw=.5)
for j,r in enumerate(get('src_4d')):
 for k,c,sgn in [('AB',O,-1),('BA',T,1)]:
  for i in range(int(r[k])):a.scatter([sgn*(i+1)],[j],s=39,color=c,ec='white',lw=.4)
 a.text(7,j,r['return_episodes'],color=P,size=8.3,weight='bold',va='center',ha='center')
mid(225,216,'往返次数',6.7,P,True);mid(132,216,'鲍曼 → 纹带',6.8,'#AA4926');mid(188,216,'反向',6.8,T)
r4=get('src_4c_new')
a4=[]
for j,id0 in enumerate([0,6,3]):
 aa=ax(282+78*j,238,64,80);a4.append(aa);aa.set(xlim=(-.43,2.43),ylim=(0,100),xticks=[0,1,2],xticklabels=rs,yticks=[0,50,100]);aa.tick_params(length=0)
 if j:aa.set_yticklabels([])
 else:aa.set_ylabel('菌种贡献 (%)')
 for sp in aa.spines.values():sp.set_visible(False)
 sub=r4[id0:id0+3];mid(314+j*78,215,'P%02d'%(people.index(sub[0]['person'])+1),7.6,K,True)
 prev0=None
 for k,r in enumerate(sub):
  parts=[('AB',T),('CS',O),('other',G)]
  st=0;now={}
  assert abs(sum(float(r[t]) for t,c in parts)-1)<1e-7
  for lab,c in parts:
   w=float(r[lab])*100;now[lab]=(st,st+w)
   if k:ribbon(aa,k-1+.355,*prev0[lab],k-.355,st,st+w,c,.32)
   aa.bar(k,w,bottom=st,width=.71,color=c,ec='none')
   qaNumbers.append(['4c','src_4c_new','P%02d'%(people.index(r['person'])+1),rs[k]+' '+lab,'%',w,'',''])
   if w>.01:
    y=st+w/2
    if w<8:
     aa.plot([k+.31,k+.53],[y,y],color='#596d7b',lw=.65,clip_on=False,zorder=6)
     aa.text(k+.59,y,'%.1f'%w,size=5.87,ha='left',va='center',color=K,weight='bold',clip_on=False,zorder=6)
    else:
     aa.text(k,y,'%.1f'%w,size=5.88,ha='center',va='center',color='white' if lab=='AB' else '#13232c',weight='bold',zorder=6)
   st+=w
  aa.text(k,111,'%d'%round(float(r['total'])*1e6),size=6.6,ha='center',va='center')
  prev0=now
check(a4)
key(262,342,'鲍曼不动杆菌',T);key(338,342,'纹带棒状杆菌',O);key(412,342,'其他可归属菌种',G)
txt(10,356,'a–c    通路总丰度比 0.80–1.25。c 柱顶为通路总相对丰度（×10⁻⁶），柱内为各菌种占可归属物种通路丰度之和的百分比。',6.55,D)
rule(10,366,510,366)
panel('d',9,381,'全部相邻标本对');panel('e',173,381,'同一患者的两种情况');panel('f',343,381,'群落组成调整前后')
r=get('src_4e');a=ax(38,402,108,80)
strip(a,[col([q for q in r if q['switch']==str(g)],'lead')*100 for g in [0,1]],[S,P],.44)
a.set(xticks=[0,1],xticklabels=['保持 (142)','更替 (66)'],ylabel='主要贡献菌改变的通路 (%)',yticks=[0,50,100]);grid(a)
pairs=np.array([[float(q[t])*100 for t in ['0','1']] for q in get('src_4f')])
a=ax(200,402,116,80)
for u,q in pairs:
 c=P if q>u else O;a.plot([0,1],[u,q],color=c,lw=.7,alpha=.57,marker='o',ms=2.5,markeredgecolor='white',mew=.3)
a.plot([0,1],[21.6,56.5],color=K,lw=1.7,marker='D',ms=4)
a.set(xlim=(-.2,1.2),xticks=[0,1],xticklabels=['保持','更替'],yticks=[0,50,100],ylabel='主要贡献菌改变 (%)');grid(a)
a=ax(388,402,110,80);a.axvline(0,c=G,lw=.7,ls='--')
for j,(est,lo,hi) in enumerate([(49.5,40.8,58.3),(2.6,-4.3,9.6)]):
 ci(a,j,est,lo,hi,[P,D][j]);a.text(est+4 if j else est,j-.21,str(est),size=7,ha='center',va='center',color=K)
a.set(ylim=(1.48,-.55),xlim=(-11,67),yticks=[0,1],yticklabels=['基础调整','加入组成距离'],xticks=[0,20,40,60]);a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
txt(10,508,'d–f    不限通路总丰度比。d 为 208 对深咳痰，e 为 23 人自身对照，菱形为均值。f 为组间差及 95% CI（百分点）。',6.7,D)
end()