import os,hashlib,shutil,sys,csv
from pathlib import Path as F
assert os.environ.get('SLURM_JOB_ID')
art=F('../P23_R15_20261225_design')
f1=F('../P23_iMeta_20261226_R32_D01')
for fn in ['labels.json','labels.txt']:shutil.copyfile(f1/fn,fn)
exec(F('../P23_R17_20261225_R1/plots.py').read_text().split('def ga():')[0])
oget=get
def get(n):
 if n in ('src_1ddet','src_1drel','src_1dtop'):
  d=readrows(n+'.tsv');assert [int(x['id'])for x in d]==[470,43770,1303,573,43675,1406,28037]
  return d
 return oget(n)
labelmap={470:'A. baumannii',43770:'C. striatum',1303:'S. oralis',573:'K. pneumoniae',1406:'P. polymyxa',43675:'R. mucilaginosa',28037:'S. mitis'}
p0=src('Q1')
a=p0.index("['A. baumannii'");b=p0.index('][i]',a)+4
p0=p0[:a]+"labelmap[int(q['id'])]"+p0[b:]
p0=p0.replace("'100' if v0==100 else '%.1f'%v0","'<0.001' if 0<v0<0.001 else '100' if v0==100 else '%.1f'%v0").replace("6.05,'white' if val>.69","5.15 if 0<v0<0.001 else 6.05,'white' if val>.69")
exec(p0)
F('cnpdf').mkdir(exist_ok=True)
shutil.copyfile('P23_Q01.pdf','cnpdf/2.pdf')
enScript=(f1/'fig.py').read_text().split('def archive')[0].splitlines()
enScript='\n'.join(enScript[:8]+enScript[11:15]+enScript[22:]).replace('for j in range(2,39):','for j in [2]:')
exec(enScript)
print(checks)
from zipfile import ZipFile,ZIP_DEFLATED
from PIL import ImageChops
checks=[]
with ZipFile('arch.zip')as r,ZipFile('fig1.zip','w',ZIP_DEFLATED)as z:
 for lang,pdf,png in [('CN','P23_Q01.pdf','P23_Q01.png'),('EN','EN/Figure_1.pdf','EN/2.png')]:
  with fitz.open(pdf)as d,fitz.open(stream=r.read(lang+'.pdf'),filetype='pdf')as prev:
   g=d[0];assert g.rect==prev[0].rect
   tx=g.get_text()
   print(lang,'shows', '<0.001'in tx, '31.4'in tx, [(s[:20])for s in tx.splitlines() if 'poly' in s or '0.00' in s])
   for ext,fn in [('PDF',pdf),('PNG',png)]:z.write(fn,'Artwork/'+lang+'/'+ext+'/Figure_1.'+ext.lower())
   z.writestr('Artwork/Editable/'+lang+'/Figure_1.svg',g.get_svg_image(text_as_path=False))
   if lang=='EN':
    p=g.get_pixmap(dpi=600,alpha=False);im=Image.frombytes('RGB',(p.width,p.height),p.samples)
    bb=io.BytesIO();im.save(bb,'TIFF',compression='tiff_adobe_deflate',dpi=(600,600))
    z.writestr('Artwork/EN/TIFF/Figure_1.tif',bb.getvalue())
   def gray(g):
    p=g.get_pixmap(matrix=fitz.Matrix(2,2),colorspace=fitz.csGRAY)
    return Image.frombytes('L',(p.width,p.height),p.samples)
   diff=ImageChops.difference(gray(g),gray(prev[0])).point(lambda a:255 if a>5 else 0)
   print('affected',diff.getbbox())
   checks.append([lang,diff.getbbox(),[x for x in tx.splitlines()if 'poly'in x or '0.00' in x]])
   g.get_pixmap(matrix=fitz.Matrix(2.25,2.25)).save('proof1'+lang+'.png')
   z.write('proof1'+lang+'.png')
 for ff in F('.').glob('P23_Q01_align*.json'):z.write(ff)
 z.writestr('checks1.json',json.dumps(checks))
print('FIG1',hashlib.sha256(F('fig1.zip').read_bytes()).hexdigest())
