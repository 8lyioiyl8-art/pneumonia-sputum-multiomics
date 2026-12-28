import zipfile,fitz,os,hashlib,re,json
from pathlib import Path as P
from xml.etree import ElementTree as T
assert os.getenv('SLURM_JOB_ID')
a={}
for d in ['EN','Arts','Revised']:
 for f in P(d).glob('*.pdf'):a[f.name]=f
print(len(a));assert len(a)==39
with zipfile.ZipFile('editable.zip','w',zipfile.ZIP_DEFLATED,compresslevel=4)as z:
 records=['lang\tfile\tpdf_sha256\ttype_runs\tbitmap_layers\tvector_paths\tpixels_file_sha256\tpixels\tinches']
 for k,f in sorted(a.items()):
  if k.startswith('Graphical_'):n=1
  elif k.startswith('TOC_'):n='toc'
  elif k.startswith('Figure_S'):n=(33+[8,14,16,17,20,22].index(int(k.split('_')[1][1:]))) if 'continued' in k else 7+int(k[8:-4])
  else:n=1+int(k[7:-4])
  for l,u in [('EN',f),('CN',P('cnpdf')/(str(n)+'.pdf'))]:
   if not u.exists():continue
   with fitz.open(u)as doc:
    g=doc[0]
    if l=='EN' and n==4:print('F3',g.get_text()[0:2200])
    svg=g.get_svg_image(text_as_path=False)
    T.fromstring(svg)
    z.writestr(l+'/'+u.stem+'.svg',svg)
    from PIL import Image
    png=u.with_name(str(n)+'.png')
    pp=hashlib.sha256(png.read_bytes()).hexdigest() if l=='EN' else ''
    px=str(Image.open(png).size)if l=='EN' else ''
    records.append('\t'.join([l,u.stem,hashlib.sha256(u.read_bytes()).hexdigest(),str(svg.count('<text')),str(svg.count('<image')),str(svg.count('<path')),pp,px,str((round(g.rect.width/72,3),round(g.rect.height/72,3)))]))
 z.writestr('Vectors.tsv','\n'.join(records))
P('vectors.tsv').write_text('\n'.join(records))
print('vector objects',len(records)-1)
