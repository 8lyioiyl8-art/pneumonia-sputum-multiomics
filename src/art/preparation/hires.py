import zipfile,fitz,os,hashlib,re,json,io
from pathlib import Path as P
from PIL import Image
assert os.getenv('SLURM_JOB_ID')
a={}
for d in ['EN','Arts','Revised']:
 for f in P(d).glob('*.pdf'):a[f.name]=f
assert len(a)==39
for subset in ['main','sup']:
 with zipfile.ZipFile('high_'+subset+'.zip','w',zipfile.ZIP_STORED)as z:
  ls=['stem\tvector_sha256\tdpi\twidth_in_pixels\theight_in_pixels\tbytes\ttiff_sha256']
  for k,f in sorted(a.items()):
   if ('_S' in k)!=(subset=='sup'):continue
   dpi=360 if subset=='sup' else (400 if k=='Graphical_Abstract.pdf'else 600)
   with fitz.open(f)as doc:
    page=doc[0]
    pix=page.get_pixmap(dpi=dpi,alpha=False)
    im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
    bb=io.BytesIO();im.save(bb,'TIFF',compression='tiff_adobe_deflate',dpi=(dpi,dpi))
    data=bb.getvalue()
    test=Image.open(io.BytesIO(data));test.load();assert test.size==im.size
    z.writestr(f.stem+'.tif',data)
    ls.append('\t'.join(map(str,[f.stem,hashlib.sha256(f.read_bytes()).hexdigest(),dpi,pix.width,pix.height,len(data),hashlib.sha256(data).hexdigest()])))
    print(k,len(data));del im,bb,pix,test
  z.writestr('Raster_'+subset+'.tsv','\n'.join(ls))
