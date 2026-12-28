from core import *
from PIL import Image,ImageDraw
import fitz,subprocess,ast,shutil
assert os.environ.get('SLURM_JOB_ID')
out=P('plates');out.mkdir(exist_ok=True)
loc=get('lex.json');ls=read(I/'41_labels.tsv')[1:];figs=read(I/'40_figures.tsv')[1:]
fontdir=next(d for d in [P('/usr/share/fonts/dejavu'),*P(os.environ['P23_DATA_HOME']+'/base/environments/source/evn/envs/p1-plotting/lib/python3.11/site-packages/matplotlib/mpl-data/fonts').glob('ttf')] if (d/'DejaVuSans.ttf').is_file())
fnt={str(a)+str(b):fitz.Font(fontfile=str(fontdir/('DejaVuSans'+('-'if a or b else '')+('Bold'if a else '')+('Oblique'if b else '')+'.ttf'))) for a in (0,1)for b in (0,1)}
han=lambda s:bool(re.search('[一-鿿]',s))
log=[['figure','draw_id','cn','en','x','y','angle','pt','stretch','width','face','color']]
pics=[['ID','PDF','PNG','width','height','recorded','translated','embedded_sha','remainingHan','pdf_sha']]
bad=set()
def ink(pg,cn,en,x,y,sz,bold,italic,cl,angle=0,anchor=0,mx=1e4):
 face=str(int(bool(bold)))+str(int(bool(italic)))
 f=fnt[face];rot=math.radians(angle)
 col=fitz.sRGB_to_pdf(cl)
 if K=='G00':
  en={'Same sputum sample':'Same deep-cough sample','121 admissions · 340 sputum specimens':'121 admissions · 340 deep-cough sputum samples','Regained dominance  8':'Transient replacement and return  8','Mean % of pathways changing lead contributor (23 patients, paired)':'Mean % of pathways with a new lead contributor (23 patients, paired)','Dominant retained':'Dominant species retained','Dominant replaced':'Dominant species replaced','Bidirectional exchange':'Lead contributor changes both ways','Change in composition and function':'Changes in composition and functional profile','Both changes correlate positively':'Both changes correlate positively with metabolomic change','Bands show species contributions':'Bands show proportional contributions','Peptidoglycan precursor III · Reversals in 3 patients':'Peptidoglycan precursor biosynthesis III · Reversals in 3 patients'}.get(en,en)
  if 'Transient replacement' in en:mx=125
  if 'Dominant species ' in en and anchor==1:mx=65
  if 'Both changes' in en:en='Positive associations for both magnitudes of change'
  if 'deep-cough sample' in en:en='Same deep-cough sputum'
 if K=='G03' and cn=='同次住院 R1 与 R3 的检出情况':en='Paired R1 and R3 detection within admissions'
 if K in ('G04','G34'):
  en={'Bidirectional pathways':'Pathways with changes in both directions','Reversal pathways':'Within-admission reversals by pathway','Leading species and all contributions':'Top rank and distribution of contributions','Same leader':'Same lead contributor','New leader':'New lead contributor','Leader change (%)':'Lead contributor change (%)','Both MAGs only':'MAG support at both visits only','Both and reversal count pathways.':'Both directions and reversals are counted by pathway.','Both':'Both ways','Serine and glycine I':'Serine and glycine synthesis I','Adenosine nucleotides I':'De novo adenosine nucleotide synthesis I','Peptidoglycan precursor III':'Peptidoglycan precursor synthesis III','Focal pair and peptidoglycan precursor III replacements':'All focal-pair replacements and the example of peptidoglycan precursor biosynthesis III'}.get(en,en)
  if cn in ('同次住院往返通路','双向更替通路'):mx=84
  if cn in ('首位保持','首位更替'):mx=86
  if 'All focal-pair' in en:mx=345
 if K=='G05' and re.match('^(Base|Joint) · ',en):en+=' patients';mx=45
 if K=='G06':en=en.replace('58 same-day cases','58 patients with same-day tests').replace('Within-stay slope','Within-admission slope')
 if K=='G15' and '0/16' in en:en=en.replace('positive pre-imputation signals in 0/16 batch 2 QC injections','no positive signal before imputation in any batch 2 QC injection (0/16)')
 drid=str(len(log))
 if 1241<=len(log)<=1262 or 1866<=len(log)<=1869 or 2466<=len(log)<=2473 or 2485<=len(log)<=2490:
  x-=4.6;mx-=4.6
 en=opt['labels'].get(drid,en)
 if drid in opt.get('width',{}):mx=opt['width'][drid]
 for c in en:
  if not f.has_glyph(ord(c)) and ord(c)>32:bad.add(c)
 if drid in opt.get('lines',{}):
  lines,step,bias=opt['lines'][drid]
  assert not angle and ' '.join(lines)==en
  middle=x+(.5-anchor)*mx
  ty=y+bias
  sz*=.9
  wds=[f.text_length(v,fontsize=sz)for v in lines]
  sc=min(1,mx/max(wds))
  if not pg.get_fonts()or ('F'+face)not in [k[4]for k in pg.get_fonts()]:pg.insert_font(fontname='F'+face,fontbuffer=f.buffer)
  for j,name in enumerate(lines):
   pt=fitz.Point(middle-wds[j]*sc*.5, ty+step*j)
   pg.insert_text(pt,name,fontname='F'+face,fontsize=sz,color=col,morph=(pt,fitz.Matrix(sc,1)))
  log.append([K,len(log),cn,en,round(middle-max(wds)*sc/2,2),round(ty,2),angle,round(sz,2),round(sc,3),round(max(wds)*sc,2),face,cl])
  return
 raw=f.text_length(en,fontsize=sz)
 if raw>mx and mx>0:
  fact=max(.83,min(1,(mx/raw)**.42));sz*=fact;raw*=fact
 sc=min(1,mx/max(raw,.01))
 if not sc>0:raise ValueError((cn,x,y,mx))
 width=raw*sc
 u=x-anchor*width*math.cos(rot);v=y+anchor*width*math.sin(rot)
 pt=fitz.Point(u,v)
 if not pg.get_fonts() or ('F'+face)not in [k[4]for k in pg.get_fonts()]:
  pg.insert_font(fontname='F'+face,fontbuffer=f.buffer)
 pg.insert_text(pt,en,fontname='F'+face,fontsize=sz,color=col,morph=(pt,fitz.Matrix(sc,1)*fitz.Matrix(angle)))
 log.append([K,len(log),cn,en,round(u,2),round(v,2),round(angle,1),round(sz,2),round(sc,3),round(width,2),face,cl])
def svg(name):
 root=ET.parse(I/('vectors/'+name+'.svg'));wd,ht=map(float,root.getroot().get('viewBox').split()[2:]);texts=[]
 for e in list(root.iter('{*}text')):
  st=e.get('style');cn=e.text;en=loc.get(cn,cn);sz=float(re.search(r'([\d.]+)px',st)[1]);cl=int(re.search(r'#([a-fA-F0-9]{6})',st)[1],16)
  a=.5 if 'middle'in st else int('anchor: end'in st)
  tf=e.get('transform','');br='700'in st or 'bold'in st;it='italic'in st or en in ('A. baumannii','C. striatum','S. infantis','S. oralis','K. pneumoniae','R. mucilaginosa')
  if e.get('x') is None:x,y=map(float,tf[10:].split(')')[0].split())
  else:x,y=float(e.get('x')),float(e.get('y'))
  r=90 if 'rotate(-90'in tf else 0
  nom=sum((1 if han(c)or ord(c)>0xf000 else fnt['00'].text_length(c,fontsize=1))for c in cn)*sz
  mx=1e4 if not han(cn) else nom*1.1+2
  if r==0 and han(cn):mx=min(mx, (x-1)/a if a else wd,(wd-1-x)/(1-a) if a!=1 else wd)
  if han(cn):
   en={'深咳痰':'Sputum','深咳痰份数':'Sputum samples','限制':'Criteria','代谢峰':'Peak','优势菌更替':'Species replaced','主要贡献菌更替的范围':'Leading contributor changes','肺炎患者的连续观察':'Pneumonia follow-up','通路相对丰度及其纵向变化':'Longitudinal relative pathway abundance','指定菌对的全部更替及肽聚糖前体合成Ⅲ通路实例':'Focal pair and peptidoglycan precursor III replacements','甲醛氧化Ⅰ':'Formaldehyde oxidation I','同次住院往返通路':'Reversal pathways','病史与用药':'History + drugs'}.get(cn,en)
   if br and len(cn)>6 or len(cn)>18:mx=min(mx*1.14,2*min(x-1,wd-x-1) if a==.5 else wd-2-x if not a else x-1)
   if en=='Formaldehyde oxidation I':mx*=1.44
   if K=='G32'and cn=='优势菌更替':en='Replacement'
   if K=='G32'and cn=='优势菌保持':en='Persistence'
   if cn=='化学类别及代表峰数':mx=56;en='Class and peak count'
   if en=='Longitudinal relative pathway abundance':mx=100;en='Relative pathway abundance over time'
   if cn=='调整差':mx=16;en='Adj. Δ'
  texts.append([cn,en,x,y,sz,br,it,cl,r,a,mx])
  e.getparent().remove(e)
 if K=='G25':
  for el in list(root.iter('{*}image')):el.getparent().remove(el)
 env={k:v for k,v in os.environ.items() if k not in ('LD_PRELOAD','LD_LIBRARY_PATH','PYTHONPATH')}
 data=subprocess.check_output(['rsvg-convert','-d','72','-p','72','-f','pdf'],input=ET.tostring(root),env=env)
 doc=fitz.open(stream=data,filetype='pdf');pg=doc[0]
 if True:
  orig=doc;doc=fitz.open();pg=doc.new_page(width=wd,height=ht);pg.show_pdf_page(pg.rect,orig,0,keep_proportion=False)
 for args in texts:ink(pg,*args)
 if name=='G25':
  part=svg('G25_b')
  pg.show_pdf_page(fitz.Rect(0,144,520,325),part,0)
 return doc
def sourced(name):
 ga=name=='G00';f=P('../P23_R14_20261225_GA_V08/V08.pdf')if ga else I/('vectors/'+name+'.pdf')
 doc=fitz.open(f);pg=doc[0];wd,ht=pg.rect.width,pg.rect.height
 lines=[l for b in pg.get_text('dict',flags=3)['blocks']for l in b.get('lines',[])if any(q['text'].strip() for q in l['spans'])]
 pg.wrap_contents()
 for xref in pg.get_contents():
  stream=doc.xref_stream(xref)
  doc.update_stream(xref,re.sub(rb'\bBT\b.*?\bET\b',b'',stream,flags=re.S))
 doc=fitz.open(stream=doc.tobytes(garbage=3),filetype='pdf')
 pg=doc[0];assert not pg.get_text().strip(),name
 for ix,line in enumerate(lines):
  s=line['spans'][0];x,y=s['origin'];sz=s['size'];bo='Bold'in s['font'];it=('Oblique'in s['font']or'Italic'in s['font']);ang=math.degrees(math.atan2(-line['dir'][1],line['dir'][0]))
  cn=''.join(v['text']for v in line['spans']);wx=line['bbox'][2]-line['bbox'][0];wy=line['bbox'][3]-line['bbox'][1];ww=abs(wx*line['dir'][0])+abs(wy*line['dir'][1])
  if ga:
   cn=next((v[6] for v in ls if v[0]==K and v[6].replace(' ','')==cn.replace(' ','')),cn)
   if ix in [19,20,25,28,29]:cn=[k[6]for k in ls if k[0]==K][{19:19,20:20,25:25,28:26,29:29}[ix]]
   en=loc.get(cn,cn);anc=.5;mx=ww+2;x+=ww*.5
   if ix in (0,1,6,7,26,27,41):x=s['origin'][0];anc=0
   mx={0:108,1:110,5:46,6:75,7:75,8:131,9:124,13:43,14:115,15:125,16:43,17:118,18:122,19:212,20:208,21:57,23:57,25:198,26:69,27:61,28:82,29:67,30:197,40:105,41:55,42:139,43:140,44:133,48:16,49:16,50:16,51:16,52:140,53:139}.get(ix,mx)
   if ix==5:en='Same sputum sample'
   if ix==19:sz=9.8
   if ix==28:mx=76;en='Bidirectional exchange'
   if ix==25:sz=7.3
   if ix in (21,23):x=217;anc=1;en=['Dominant retained','Dominant replaced'][int(ix==23)]
   if ix in (26,27):it=True
   if ix==40:x=228
   if ix in [13,16]:en=['Same R1/R3','Different R1/R3'][int(ix==16)]
   if ix==19:en='Redistribution of species contributions to pathways'
   if ix==30:en='Peptidoglycan precursor III · Reversals in 3 patients'
   if ix==53:en='Both changes correlate positively'
   if ix==25:en='Similar total abundance · 78 patients · 256 pathways'
  else:
   anc=0;mx=1e4
   if han(cn):
    en=''.join([(' '+loc[s0['text']]+' ' if han(s0['text']) else s0['text'])for s0 in line['spans']]).strip()
    en=re.sub('  +',' ',en).replace('β- lactamase','β-lactamase')
    if K=='G17'and '102' in cn:en='102 sputum pairs      Gray, neither      Gold, R1 only      Blue, R3 only      Green, both'
    if K=='G17'and 'R3' in cn and '102'not in cn:en='Pathway detection at R1 and R3   ·   One admission per column'
    if K=='G26':en=en.replace('Lumbar spine degeneration and disc herniation','Lumbar degeneration and herniated disc').replace('Chronic obstructive pulmonary disease','COPD').replace('Benign prostatic hyperplasia','Prostatic hyperplasia').replace('Coronary heart disease','Coronary disease')
    if cn=='蛋白实测次数':en='Measured counts per protein'
    if cn=='氯':en='Cl⁻'
    if K=='G35':en=en.replace('History and drugs','History + drugs').replace('Positive','Pos.').replace('Negative','Neg.')
    mx=ww*1.17+5
    if abs(ang)<.01:
     if (x<wd*.23 and y>ht*.08 and y<ht*.92) or (K in ('G26','G28','G33')and .39*wd<x<.75*wd and .075*ht<y<ht*.92):
      anc=1;x+=ww;mx=min(x-4,max(mx,ww*1.6))
     else:
      x+=ww*.5;anc=.5;mx=min(mx,x*2-3,(wd-x)*2-3)
    else:
     x+=ww*.5*line['dir'][0];y+=ww*.5*line['dir'][1];anc=.5
   else:en=cn
  if K=='G33'and cn in ('界内','界外'):x=s['origin'][0]+3;anc=0;mx=55
  if K=='G23'and cn=='代表峰':en='Representative peaks';mx=104
  if K=='G11':en=en.replace(' Patients',' patients')
  if han(en):raise ValueError((ix,en))
  ink(pg,cn,en,x,y,sz,bo,it,s['color'],ang,anc,mx)
 return doc
for row in figs:
 K=row[0];a=len(log);path=out/(K+'.pdf');photo=out/(K+'.png')
 if K not in rerender:
  rows=[v for v in prev[1:] if v[0]==K];log.extend(rows)
  pf=next(v for v in oldpic if v[0]==K)
  for suffix in ('pdf','png','jpg'):
   nm=K+'.'+suffix;shutil.copyfile(prior/'plates'/nm,out/nm)
  assert fhash(path)==pf[-1] and fhash(photo)==pf[7]
  pics.append(pf);continue
 doc=svg(K) if (I/('vectors/'+K+'.svg')).exists() else sourced(K)
 doc.set_metadata({'title':K+' | P23 | C01 | English review'})
 doc.subset_fonts()
 path.write_bytes(doc.tobytes(garbage=4,deflate=True,clean=True));doc.close();doc=fitz.open(path);pg=doc[0]
 width,height=ast.literal_eval(row[8])
 pix=pg.get_pixmap(matrix=fitz.Matrix(width/pg.rect.width,height/pg.rect.height),alpha=False)
 im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples).crop((0,0,width,height))
 im.save(photo,dpi=(width/pg.rect.width*72,)*2,compress_level=5)
 im.thumbnail((1140,1330));im.save(out/(K+'.jpg'),quality=93)
 pics.append([K,path.name,photo.name,width,height,row[10],len(log)-a,fhash(photo),han(pg.get_text()),fhash(path)])
 print(K,len(log)-a,len(pg.get_text()),bad,flush=True)
 dump('draw.tsv',log);dump('pic.tsv',pics)
assert not bad,bad