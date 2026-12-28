import os,json,fitz,re,hashlib,io,shutil,csv,math
from pathlib import Path as Path
from PIL import Image,ImageOps,ImageDraw
assert os.environ.get('SLURM_JOB_ID')
out=Path('Arts');out.mkdir(exist_ok=True)
V=Path('inspect');V.mkdir(exist_ok=True)
a=json.load(open('labels.json',encoding='utf8'));b={i.split('|')[0]:i.split('|')[1:]for i in Path('labels.txt').read_text('utf8').splitlines()}
lex={int(k):dict(zip(v,b[k],strict=True))for k,v in a.items()}
with fitz.open('../P23_R15_20261225_design/P23_Journal.pdf') as df:
 assert hashlib.sha256(Path('../P23_R15_20261225_design/P23_JS21.png').read_bytes()).digest()==hashlib.sha256(Path('../P23_R17_20261225_R1/FigS21.png').read_bytes()).digest()
 d=fitz.open();d.insert_pdf(df,from_page=6,to_page=6);d.save('s21heavydraft.pdf')
def lines(g):
 return [li for block in g.get_text('rawdict',flags=0)['blocks'] for li in block.get('lines',[])]
def string(li):return ''.join(c['c']for sp in li['spans']for c in sp['chars'])
def cn(t):return re.search('[\u4e00-\u9fff\ufffd]',t)
L=[string(li)for li in lines(d[0]) if cn(string(li))]
print('labels 28',L)
lex[28]={}
for x in L:
 for k,w in [('优势菌更替的时间','Timing of switch'),('主要贡献菌改变的通路比例','Proportion switching leader'),('菌种贡献分布的总变差距离','Total variation in contributions'),('优势菌保持','Same dominant'),('优势菌更替','New dominant'),('每行','One patient per row, by switch interval'),('通路数','Pathways'),('通路比例','Pathways (%)'),('平均总变差距离','Mean total variation'),('前 13','Rows 1–13 switched at R1–R2, rows 14–23 at R2–R3. Only pathways assigned at all three visits in the same admission are included.'),('圆点','Circles, same dominant species. Diamonds, new dominant species. Lines link paired observations. Row numbers are figure-specific.')]:
  if k in x:lex[28][x]=(x[:2] if x[0] in 'abc' else '')+w;break
print('missed28',set(L)-set(lex[28]))
ff='/usr/share/fonts/dejavu/DejaVuSansCondensed'
fonts={n:ff+po+'.ttf' for n,po in [('ER',''),('EB','-Bold'),('EO','-Oblique')]}
fm={k:fitz.Font(fontfile=f)for k,f in fonts.items()}
def savepng(d,tg,j):
 g=d[0]; g.get_pixmap(matrix=fitz.Matrix(2.8,2.8),alpha=False).save(str(out/(str(j)+'.png')))
 im=Image.open(out/(str(j)+'.png')).convert('RGB')
 im.thumbnail((1030,1210)if j<=7 else (740,900));im.save(V/(str(j)+'.jpg'),quality=94)
def figid(j):
 return ('Figure_'+str(j-1) if j<=7 else 'Figure_S'+str(j-7) if j<=32 else 'Figure_S'+str([8,14,16,17,20,22][j-33])+'_continued')
def rgb(n):return tuple(((n>>v)&255)/255 for v in (16,8,0))
def mk(g,org,s,en,k,pt,r,sc=1,col=(.1,.16,.22)):
 if not en:return
 font=fm[k]
 if k not in [v[4]for v in g.get_fonts()]:g.insert_font(fontname=k,fontfile=fonts[k])
 p=fitz.Point(org)
 g.insert_text(p,en,fontsize=pt,fontname=k,color=col,rotate=0,morph=(p,fitz.Matrix(sc,1)*fitz.Matrix(r)),overlay=True)
stats=[];checks=[]
for j in [j for j in range(2,39) if j in [13,15,19]]:
 if j<13:
  shutil.copy("EN/"+figid(j)+".pdf",out/(figid(j)+".pdf"))
  with fitz.open(out/(figid(j)+'.pdf'))as doc:savepng(doc,None,j)
  continue
 doc=fitz.open('cnpdf/%d.pdf'%j);g=doc[0];q=[]
 for li in lines(g):
  x=string(li)
  if not cn(x):continue
  dest=lex[j].get(x)
  if not dest:
   print("MISSING",j,repr(x));continue
  r=round(math.degrees(math.atan2(-li['dir'][1],li['dir'][0])))%360
  if r%90:print('rotation',j,r,x)
  sp=max(li['spans'],key=lambda s:len(s['chars']))
  c=[ch for s in li['spans'] for ch in s['chars']]
  # A narrow midline through the lettering removes text only, leaving data paths intact.
  box=fitz.Rect(li['bbox']);line=fitz.Rect(box)
  if r%180==0:line.y0=box.y0+box.height*.48;line.y1=line.y0+.075
  else:line.x0=box.x0+box.width*.48;line.x1=line.x0+.075
  if False:
   for ch in c:
    rr=fitz.Rect(ch['bbox']);pp=(rr.tl+rr.br)*.5;g.add_redact_annot(fitz.Rect(pp.x-.06,pp.y-.06,pp.x+.06,pp.y+.06),fill=False,cross_out=False)
  else:pass
  bold='bold' in sp['font'].lower() or bool(re.match(r'^[a-f] ',x))
  k='EB' if bold else ('EO' if re.match('^[A-Z][.] [a-z]+$',dest) else 'ER')
  pt=sp['size'];sz=box.width if r%180==0 else box.height
  org=list(c[0]['origin']);tw=fm[k].text_length(dest,fontsize=pt)
  if r%90:sz=fitz.Point(c[-1]["origin"]).distance_to(fitz.Point(c[0]["origin"]))+pt
  space=sz
  if sz<42:space=sz+4
  if j in (9,17,24,25,30,31,36):space=sz+4
  if x.startswith(('R1  (','R2  (','R3  (','菌种对','试验','b ','d ','a ','c '))or (pt>=8 and sz>58):space=sz*1.06
  if j==28:space=min(sz*1.24,446)
  if j==9 and ('同日' in x or '首日' in x):space=sz*1.03
  pt2=min(pt, max(pt*.80,pt*space/max(.1,tw)))
  stretch=min(1,space/(tw*pt2/pt));nr=tw*stretch*pt2/pt
  align=0.5
  if re.match(r'^[a-f][ –]',x) or (pt>=8 and sz>68 and j<=7):align=0
  if j in [24,25,30] and r==0 and box.x0<g.rect.width*.35:align=1
  for u in [0,1]:org[u]+=(sz-nr)*align*li['dir'][u]
  if r==0:
   org[0]=max(1.5,min(g.rect.width-nr-1.5,org[0]));org[1]=min(g.rect.height-1.3-pt2*.2,org[1]-(pt-pt2)*.34)
  q.append((org,x,dest,k,pt2,r,stretch,rgb(sp['color'])))
  stats.append([j,x,dest,round(pt2,2),round(stretch,2),r])
 print('redact',j,len(q))
 stream=g.read_contents()
 chunks=re.findall(rb'BT\s.*?\sET',stream,re.S)
 cnset=set(''.join(k[1]for k in q));cnset=[cc.encode('utf-16be') for cc in cnset if cn(cc)]
 def rm(m):
  chunk=m[0]
  if any(cc in chunk for cc in cnset):
   print("label BT",j,repr(chunk[:90]));return b''
  return chunk
 target=re.sub(rb'BT\s.*?\sET',rm,stream,flags=re.S)
 print('streams',j,len(chunks),len(stream),len(target),repr(chunks[-1][:170]))
 assert len(g.get_contents())==1
 doc.update_stream(g.get_contents()[0],target)
 left=[string(li) for li in lines(g) if cn(string(li))]
 if left:
  print("residual after BT",j,left)
  for li in lines(g):
   if cn(string(li)):g.draw_rect(li['bbox'],color=None,fill=(1,1,1),overlay=True)
 print('after redaction',j)
 for par in q:mk(g,*par)
 left=[string(li) for li in lines(g) if cn(string(li))]
 if left:print('untranslated',j,left[:6])
 checks.append([j,len(q),len(left),round(min([k[6]for k in q]or[1]),2)])
 doc.save(out/(figid(j)+'.pdf'),garbage=1,deflate=True)
 with fitz.open(out/(figid(j)+'.pdf'))as new:savepng(new,None,j)
 if j%4==0: print('rendered',j)
def archive():
 from zipfile import ZipFile,ZIP_DEFLATED
 with ZipFile('heavy.zip','w',ZIP_DEFLATED)as z:
  for i in (13,15,19):z.write(V/(str(i)+'.jpg'))
  for f in ('heavy_qa.tsv','heavychecks.json'):z.write(f)
with open('heavy_qa.tsv','w',encoding='utf-8')as f:csv.writer(f,delimiter='\t').writerows(stats)
Path('heavychecks.json').write_text(json.dumps(checks));archive()