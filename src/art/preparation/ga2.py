import os,fitz,io,math,json,shutil
from PIL import Image,ImageDraw
from pathlib import Path as P
assert os.getenv('SLURM_JOB_ID')
im=Image.open('../P23_R17_20261225_R1/V09.png').convert('RGB')
print('original',im.size)
alpha=im.width/1440
def rc(x,y,x1,y1):return tuple(round(i*alpha) for i in(x,y,x1,y1))
ff='/usr/share/fonts/dejavu/DejaVuSansCondensed'
fonts={n:ff+po+'.ttf' for n,po in [('ER',''),('EB','-Bold'),('EO','-Oblique')]}
fm={k:fitz.Font(fontfile=f)for k,f in fonts.items()}
blue='0c2b3c';te='00677B';vio='62499F';red='AB3F20';gray='385969'
def ink(c):return tuple(bytes.fromhex(c)[k]/255 for k in range(3))
def emit(g,x,y,w,h,s,k,sz,c):
 if k not in [x[4]for x in g.get_fonts()]:g.insert_font(fontname=k,fontfile=fonts[k])
 sz=min(sz,w/fm[k].text_length(s,fontsize=1))
 v=fitz.Point(x+(w-fm[k].text_length(s,fontsize=sz))/2,y+h*.5+.35*sz)
 g.insert_text(v,s,fontsize=sz,fontname=k,color=ink(c))
def pic(g,sz,img):
 b=io.BytesIO();img.save(b,format='PNG');g.insert_image(fitz.Rect(sz),stream=b.getvalue(),keep_proportion=False)
d=fitz.open();g=d.new_page(width=720,height=392)
img=im.copy();p=ImageDraw.Draw(img);Q=[]
def label(x,y,X,Y,s,k='ER',size=18,c=blue,pt=None):
 cc=img.getpixel(rc(*((pt or (x+2,y+2))*2))[:2])
 p.rectangle(rc(x,y,X,Y),cc)
 Q.append(((x+1)*.5,y*.5,(X-x-2)*.5,(Y-y)*.5,s,k,size*.5,c))
label(277,22,572,62,'110 patients with pneumonia','EB',23)
label(275,70,551,103,'121 admissions · 340 sputum samples','ER',17,gray)
label(918,44,1068,81,'Same specimen','EB',17)
label(1212,19,1439,55,'Metagenomics','EB',22,te)
label(1213,70,1438,112,'Untargeted metabolomics','EB',18,vio)
label(36,144,341,191,'Species dominance','EB',26)
label(52,195,335,225,'88 patients · 98 admissions','ER',18,gray)
label(130,278,246,312,'Same at R1 and R3','EB',17,te)
label(35,370,340,399,'Persistent dominance   58','EB',17)
label(22,467,356,501,'Return after a transient switch   8','EB',17)
label(130,523,246,555,'Different at R1 and R3','EB',17,te)
label(35,613,340,645,'One switch   23','EB',17)
label(35,713,340,745,'Successive switches   9','EB',17)
label(405,144,1002,193,'Redistribution of species contributions to pathways','EB',23)
label(403,194,1004,231,'Mean percentage of pathways with a new leading contributor in 23 patients','ER',17,gray)
label(403,236,588,271,'Same dominant species','EB',17)
label(403,274,588,310,'New dominant species','EB',17)
label(407,328,1000,361,'Similar total abundance · all pairs · 78 patients · 256 pathways','ER',17)
label(608,398,797,430,'Bidirectional switches','EB',16)
label(447,454,630,491,'A. baumannii','EO',19,te)
label(861,454,984,491,'C. striatum','EO',19,red)
label(631,467,814,501,'Example species pair','ER',15)
label(418,520,993,561,'Peptidoglycan precursor biosynthesis III · returns in 3 patients','EB',18)
label(440,720,767,764,'Band widths show relative contributions','ER',16,gray)
label(799,721,984,764,'Other species','ER',16,gray)
label(1060,142,1415,190,'Local metabolome','EB',26)
label(1043,194,1421,234,'Within-patient comparison (schematic)','ER',18,gray)
label(1044,255,1422,303,'Changes in composition and pathway profiles','EB',18,te)
for x,s in ((1142,'Smaller'),(1275,'Larger')):
 label(x,314,x+53,347,s,'EB',16,te)
 label(x,537,x+53,573,s,'EB',16,vio)
label(1044,583,1420,634,'Change in the measured sputum metabolome','EB',18,vio)
label(1057,666,1411,729,'Greater microbial and metabolic shifts coincided','EB',21)
pic(g,g.rect,img)
for q in Q:emit(g,*q)
def done(d,name,code,w):
 d.save('EN/'+name+'.pdf',deflate=True,garbage=4)
 g=d[0];m=w/g.rect.width
 g.get_pixmap(matrix=fitz.Matrix(m,m)).save('EN/'+code+'.png')
 m=min(2.0,1440/g.rect.width)if code=='1'else 4
 g.get_pixmap(matrix=fitz.Matrix(m,m)).save('ga'+code+'.png')
done(d,'Graphical_Abstract','1',im.width)
d=fitz.open();g=d.new_page(width=50*72/25.4,height=60*72/25.4)
def txt(y,s,k='ER',size=8,c=blue):emit(g,3,y,g.rect.width-6,10,s,k,size,c)
txt(1,'Pneumonia over time','EB',9)
txt(12,'110 patients · 340 sputum samples')
for y,left,top,wd,ht in [(24,44,410,294,55),(78,477,399,456,55),(125,1043,446,380,43)]:
 if y==78:
  for ix,(x,X)in enumerate([(427,570),(856,964)]):
   pic(g,(14+ix*84,72,48+ix*80,93),im.crop(rc(x,365,X,452)))
  txt(77,'⇄','EB',16,te)
 elif y==125:
  for ix,x in enumerate((1041,1173,1305)):
   xx=18+ix*37;pic(g,(xx,115,xx+31,146),im.crop(rc(x,408,x+119,527)))
 else:pic(g,(11,y,g.rect.width-11,y+22),im.crop(rc(left,top,left+wd,top+ht)))
txt(46,'Dominance can return after a switch','EB',8,te)
txt(58,'R1              R2              R3','ER',7)
txt(93,'Leading contributors can switch','EB',7.5,red)
txt(103,'at similar total abundance','ER',7.5)
txt(147,'Composition and pathway shifts','EB',7.8,vio)
txt(157,'track metabolomic change within patients','ER',7.7,vio)
done(d,'TOC_graphic','toc',1240)
