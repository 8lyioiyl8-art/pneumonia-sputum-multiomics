panel('c',9,198,'指定菌对的全部更替及肽聚糖前体合成Ⅲ通路实例')
TC='#006F6B';OC='#B34F20';PC='#734693'
mid(61,212,'鲍曼 → 纹带',6.85,OC,True)
mid(127,212,'纹带 → 鲍曼',6.85,TC,True)
mid(201,212,'同次住院往返',6.85,PC,True)
a=ax(30,219,128,96)
b=ax(177,219,47,96)
for q in [a,b]:
 q.set_ylim(13.5,-.5);q.set_axisbelow(True);q.grid(axis='x',color=H,lw=.55)
 for sp in q.spines.values():sp.set_visible(False)
 q.tick_params(length=0,pad=2)
a.set(yticks=range(14),yticklabels=[r[0] for r in recs],xlim=(-47,47),xticks=[-40,-20,0,20,40],xticklabels=[40,20,0,20,40])
a.tick_params(axis='y',labelsize=5.7)
b.set(xlim=(0,41),xticks=[0,10,20,30],yticks=[])
for q in [a,b]:q.axvline(0,color=G,lw=.6,zorder=1)
for j,(who,l,r,n,batch) in enumerate(recs):
 if who in series:
  a.get_yticklabels()[j].set_weight('bold')
  a.get_yticklabels()[j].set_color(U)
  for q in [a,b]:q.axhspan(j-.49,j+.49,color='#EFF4F9',zorder=-3,lw=0)
 for cnt,sign,color,tc in [(l,-1,O,OC),(r,1,T,TC)]:
  if not cnt:continue
  a.barh(j,cnt*sign,height=.64,color=color)
  a.text((cnt+1.35)*sign,j,str(cnt),va='center',ha='left' if sign>0 else 'right',size=5.7,color=tc,weight='bold')
 if n:
  b.barh(j,n,height=.64,color=P)
  b.text(n+1.5,j,str(n),va='center',size=5.9,color=PC,weight='bold')
check([a,b])
mid(94,329,'相邻时点更替次数',6.65,K)
mid(200,329,'往返次数',6.65,K)
txt(12,338,'第二批占 210/214 次更替，41 次往返均来自该批 4 人。',6.65,D)
txt(12,346,__import__('os').environ['P23_EXAMPLE_LABEL'],6.6,M,True)

