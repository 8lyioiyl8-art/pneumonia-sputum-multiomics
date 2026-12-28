from pathlib import Path as File
prev=File('../P23_R17_20261225_R1')
exec((prev/'rest.py').read_text().split("panel('d',9,445")[0].replace("open('plots.py')","open('../P23_R17_20261225_R1/plots.py')"))
fam=readrows('../P23_QC46_20261225_R1/results/families.tsv')
fams={(r['key'],r['term']):r for r in fam}
panel('d',9,445,'同一重复测量模型中通过多重检验校正的关联数')
txt(508,445,'两类系数分别校正，q ≤ 0.05',7.0,D,False,'right')
txt(12,467,'可估计的关联',7.5,K,True)
txt(105,467,'峰信号',7.5,K,True)
mid(279,467,'住院均值项（项）',7.6,U,True)
mid(462,467,'住院内偏差项（项）',7.45,T,True)
rule(10,476,509,476,L,.7)
rule(10,523,509,523,L,.55)
rule(413,457,413,571,L,.6)
for l in range(6):
 xx=161+44*l
 rule(xx,478,xx,568,H,.6)
 mid(xx,579,format(l*10000,','),6.6,D)
for j,(k5,title5) in enumerate([('E03_within','菌种与代谢峰'),('E04_within','通路与代谢峰')]):
 row=fams[k5,'mean']; r1=fams[k5,'main']
 txt(12,493+47*j,title5,8.3,K,True)
 txt(12,507+47*j,format(int(row['tested']),',')+' 项',7.2,D)
 for kk,phase in enumerate(['before','after']):
  n5=int(row[phase]); r5=int(r1[phase])
  y5=490+kk*19+47*j
  txt(105,y5,['批次校正前','批次校正后'][kk],7.1,[D,K][kk],kk==1)
  x5=161+n5/10000*44
  rect(161,y5-4.7,x5-161,9.4,['#adbdcf',U][kk])
  txt(x5+5,y5,format(n5,','),7.7,U,kk==1)
  mid(462,y5,str(r5),9.2,T,True)
rule(161,568,381,568,D,.6)
end()
from PIL import ImageChops
orig=Image.open(prev/'P23_Q05.png').convert('RGB')
out=Image.open('P23_Q05.png').convert('RGB')
print(orig.size,out.size,ImageChops.difference(orig,out).getbbox())
assert orig.size==out.size and ImageChops.difference(orig,out).getbbox()[1]>int(out.height*430/593)
File('source5d.tsv').write_text('\n'.join(['\t'.join(list(fam[0]))]+['\t'.join(r.values()) for r in fam[:4]])+'\n')
