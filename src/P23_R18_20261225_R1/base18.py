import os,re,io,copy,json,zipfile,hashlib,subprocess as sp
from pathlib import Path as P
from docx import Document
from docx.shared import Pt
from docx.oxml.ns import qn
from PIL import Image,ImageChops
assert os.getenv('SLURM_JOB_ID')
def sha(b):return hashlib.sha256(b).hexdigest()
def h(p):return sha(P(p).read_bytes())
def write(i,st):
 q=p[i];rpr=copy.deepcopy(q.runs[0]._r.rPr)
 q.clear()
 for k,t in enumerate(re.split(r'((?:[A-Z][a-z]+|[A-Z]\.) (?:wexlerae|infantis|sanguinis|striatum|baumannii|lactis|mucilaginosa|pneumoniae|mirabilis|aeruginosa|polymyxa|coli|terre[a]?|oralis))',st)):
  if t:
   r=q.add_run(t);r._r.append(copy.deepcopy(rpr));r.italic=bool(k%2)
def render(n,grid=True):
 env=dict(os.environ)
 for k in ('LD_LIBRARY_PATH','PYTHONPATH','LD_PRELOAD'):env.pop(k,None)
 def run(*cmd):return sp.check_output(cmd,env=env).decode()
 print(run('bash','../P23_R12_20261225/render.sh',n+'.docx').strip())
 txt=run('pdftotext','-layout',n+'.pdf','-')
 P(n+'.txt').write_text(txt)
 pages=txt.strip('\f\n ').split('\f')
 lines=[]
 for j,page in enumerate(pages,1):
  a=[r.strip() for r in page.splitlines() if r.strip()]
  lines.append('%d %d %s ~%s'%(j,len(page),a[1][:16] if len(a)>1 else '-',a[-2][-13:] if len(a)>1 else '-'))
 P(n+'.pages').write_text('\n'.join(lines))
 if grid:
  run('pdftoppm','-scale-to','328','-jpeg',n+'.pdf',n+'p')
  for offset in range(0,len(pages),20):
   out=Image.new('RGB',(240*5,336*4),'#d6dcdf')
   for ix in range(min(20,len(pages)-offset)):
    a=Image.open(n+'p-'+str(offset+ix+1).zfill(len(str(len(pages))))+'.jpg')
    out.paste(a,(240*(ix%5),336*(ix//5)))
   out.save('view'+n+'_'+str(offset)+'.jpg',quality=92)
 return pages
def build(n,stage,layout=0):
 global p
 assert h('prev/R17.docx')=='2abca141c6e4bfd79cd118114df9e50db6238d22411f070b1de59af9be4f8310'
 d=Document('prev/R17.docx');p=d.paragraphs
 assert p[187].text.startswith('肺炎患者') and p[199].text.startswith('肺炎病程')
 changes=json.loads(P(stage+'.json').read_text(encoding='utf-8-sig'))
 for i,st in changes.items():
  i=int(i);a=st.split('\n')
  write(i,a[0])
  if len(a)>1:
   from docx.text.paragraph import Paragraph
   anchor=p[i]._p
   for x in a[1:]:
    e=copy.deepcopy(p[i]._p);anchor.addnext(e);anchor=e
    q=Paragraph(e,p[i]._parent);rpr=copy.deepcopy(p[i].runs[0]._r.rPr)
    q.clear();q.add_run(x)._r.append(rpr)
 for i in [161,164]:p[159]._p.addprevious(p[i]._p)
 part=d.part.related_parts[d.inline_shapes[4]._inline.graphic.graphicData.pic.blipFill.blip.embed]
 old=Image.open(io.BytesIO(part.blob)).convert('RGB')
 fresh=Image.open('fig/Fig4.png').convert('RGB');assert fresh.size==old.size
 print('L01 delta',fresh.size,ImageChops.difference(old,fresh).getbbox())
 part._blob=P('fig/Fig4.png').read_bytes()
 for j,ref in [(34,'3.5'),(26,'3.5、V6'),(21,'3.4')]:
  row=d.tables[2].rows[j]
  assert row.cells[0].text=='S'+str(j)
  cell=row.cells[2 if j==26 else 3];r=cell.paragraphs[0].runs[0]
  if j==26:ref='V3、V6'
  r.text=ref
  for rr in cell.paragraphs[0].runs[1:]:rr.text=''
 for i in [2,6,152]:
  p[i].paragraph_format.line_spacing=1.19 if i!=2 else 1.32
 for i in range(187,200):
  if i!=198:p[i].paragraph_format.space_after=Pt(5)
 if layout:exec(P('layout.py').read_text(),globals(),locals())
 d.core_properties.title=p[0].text;d.core_properties.subject='P23｜R18 中文审阅稿';d.core_properties.revision=18
 d.save(n+'.docx')
 print('doc',n,len(d.inline_shapes))
 pages=render(n)
 print('pages',len(pages))

