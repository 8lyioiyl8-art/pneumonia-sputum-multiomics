from zipfile import ZipFile,ZIP_DEFLATED
import fitz,os,io,json,hashlib
from PIL import Image,ImageChops
from pathlib import Path as P
with ZipFile('fig1.zip') as f, ZipFile('fix1.zip','w',ZIP_DEFLATED)as z:
 for k in f.namelist():
  b=f.read(k)
  if k=='Artwork/EN/PNG/Figure_1.png':
   doc=fitz.open(stream=f.read('Artwork/EN/PDF/Figure_1.pdf'),filetype='pdf')
   p=doc[0].get_pixmap(dpi=202,alpha=False)
   print('image',p.width,p.height)
   b=p.tobytes('png')
   P('proof1Final.png').write_bytes(b)
  if k.endswith(('.png','.tif')):
   im=Image.open(io.BytesIO(b));print(k,im.size,im.getextrema());assert min(a for a,c in im.getextrema()[:3])<100
  z.writestr(k,b)
print('fix1',hashlib.sha256(P('fix1.zip').read_bytes()).hexdigest())