exec(open('plots.py').read().split("if not F('viewV09.jpg')")[0])
exec(src('Q1').replace('end()', 'plt.close(fig)'))
n5=src('N5')
exec(n5.split("panel('d'")[0].replace('588','593').replace('a.set(ylim=(1.62,-.38),yticks=[.135,1.135],yticklabels=[\'基础模型\',\'联合模型\']',"""ci(a,2,.184,-.347,.716,T);ci(a,2.27,.204,-.488,.895,P,'^')
a.set(ylim=(2.62,-.38),yticks=[.135,1.135,2.135],yticklabels=['基础 · 86人','联合 · 86人','联合 · 83人']""").replace('56,310,129,85','56,305,129,78'))
mid(102,411,'83 人    ΔR²   +0.00312  /  +0.00296',6.7,U,True)
mid(102,422,'逐患者留出增益   −0.0093  /  −0.0151',6.6,D)
rule(10,431,510,431)
panel('d',9,445,'同一重复测量模型中通过多重校正的关联数')
txt(507,445,'按两类系数分别校正，q ≤ 0.05',6.8,D,False,'right')
for j,(u1,u2,head1,nn,cb,cc) in enumerate([(26256,3,'菌种与代谢峰','532,227',45379,3),(17459,0,'通路与代谢峰','596,700',30674,0)]):
 x=14+j*250
 txt(x,468,head1,8,K,True);txt(x+234,468,'可估计  '+nn+' 项',7,D,False,'right')
 for k,(n1,name5,cl) in enumerate([(u1,'住院均值',U),(u2,'住院内偏差',T)]):
  yy=487+k*22
  txt(x,yy,name5,7.2,K)
  rect(x+50,yy-5,139,10,H)
  if n1:rect(x+50,yy-5,np.log10(n1+1)/5*139,10,cl)
  txt(x+233,yy,format(n1,','),8.8,cl,True,'right')
 for z5 in [0,1,2,3,4,5]:
  xx=x+50+z5*139/5
  mid(xx,524,['0','1','2','3','4','5'][z5],6,D)
 mid(x+120,537,'log₁₀ (通过数 + 1)',6.8,D)
 mid(x+117,554,'校正前矩阵    均值项 {:,} 项    偏差项 {} 项'.format(cb,cc),7,K)
rule(10,565,510,565)
mid(260,579,'柱长表示对数转换后的数量，右端为实际通过数。两类系数的直接比较见补图 S16 和补表 S27。',7,D)
end()
start('S16',613)
exec("panel('b'"+n5.split("panel('d'")[1].split('end()')[0])
end('P23_QS16orig',181)
start('S16',336)
panel('a',9,13,'首次合格住院中两类斜率的直接比较')
txt(509,13,'仅用填补前有信号的标本',6.7,D,False,'right')
lev=[i for i in readrows('../P23_SV_20261225_R1/res/C07_levels.tsv') if i['family']=='E03' and i['scope']=='measured' and i['estimand']=='mean_minus_within']
a=ax(165,30,177,77);a.axvline(0,c=G,ls='--')
for j,rec in enumerate(lev):
 y=43+25.7*j
 txt(19,y,rec['peak']+'   ·   '+rec['pat_n']+' 人',7.35,K,True)
 vv,lo,hi=[float(rec[k]) for k in ('beta','lo','hi')]
 ci(a,j,vv,lo,hi,U)
 txt(360,y,'%.3f    [%.3f, %.3f]'%(vv,lo,hi),7.45,U)
a.set(ylim=(2.5,-.5),xlim=(-.12,.31),yticks=[],xlabel='均值项减偏差项（95% CI）');a.spines['left'].set_visible(False)
rule(9,138,510,138)
im=Image.open('P23_QS16orig.png')
ax(0,144,520,181,True).imshow(im,aspect='auto',extent=(0,520,181,0))
end()
start('S20',674);Bplot();end('P23_QS20',354)
exec(src('Qbase').split('def init6(choice):')[1].split('import hashlib')[0].replace('global fig,h,no,qa','').replace('start(choice,674)',"start('06',372)") if False else "pass")
exec(('def init6(choice):'+src('Qbase').split('def init6(choice):')[1].split('import hashlib')[0]).replace('start(choice,674)','start(choice,372)'))
init6('06')
for j,(lab,val) in enumerate([('主模型 57 人 · HC3','−1.057   [−1.895, −0.220]'),('住院内斜率 · 11 人','−2.527   [−9.480, 4.426]'),('共同观察的组合与实测覆盖','见补图 S20 及补表 S42')]):
 x=[92,250,425][j]
 rule(x-66,324,x+66,324)
 mid(x,337,lab,7.15,K,True);mid(x,352,val,7.1,U,True)
end()

