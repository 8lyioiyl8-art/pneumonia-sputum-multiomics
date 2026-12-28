from pathlib import Path as P
from zipfile import ZipFile as Z, ZIP_DEFLATED
from lxml import etree as ET
import collections,sys,os,json,hashlib,io,gzip,csv,re,math,struct,itertools
csv.field_size_limit(16000000)
def sha(b):return hashlib.sha256(b).hexdigest()
def fhash(f):
 with P(f).open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def loadz(b):return Z(io.BytesIO(b))
def txt(b):return b.decode('utf-8-sig')
def seq(b):return csv.reader(io.StringIO(txt(b),newline=''),delimiter='\t')
def read(f):return list(seq(P(f).read_bytes()))
def dump(n,rs):
 with P(n).open('w',encoding='utf-8-sig',newline='') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rs)
def savejson(n,d):P(n).write_text(json.dumps(d,ensure_ascii=False,indent=1),encoding='utf8')
def get(n):return json.loads(P(n).read_text(encoding='utf-8-sig'))
def abc(i):
 a=''
 while i:i,j=divmod(i-1,26);a=chr(65+j)+a
 return a
def ci(s):
 n=0
 for a in s:n=n*26+ord(a)-64
 return n
def bind(file,name):
 f=P(file)
 if not f.exists():f.mkdir()
 return f/name
R=P('../P23_Stage2_CN_20261227_C01')
if P('inputs').exists():R=P('inputs')
I=P('ledger');I.mkdir(exist_ok=True)
W=R/'Final.docx';F=R/'Final.pdf';T=R/'CNtables.zip'
def extras():
 if (R/'A.zip').is_file():return [(R/(letter+'.zip')).read_bytes() for letter in ['A','B']]
 with Z('../P23_iMeta_20261227_R32_D06/p02.zip') as z:return [z.read(next(n for n in z.namelist() if k+'_20261225_R18' in n)) for k in ['全量数据附件','分子注释基因组及关联明细']]
w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
def tx(el):return ''.join(t.text or '' for t in el.iter(w+'t'))
def word():
 d=Z(W);root=ET.fromstring(d.read('word/document.xml'));b=root.find(w+'body')
 rel={s.get('Id'):s.get('Target') for s in ET.fromstring(d.read('word/_rels/document.xml.rels'))}
 return d,root,b,rel,b.findall(w+'p')
def shapes():
 d,root,b,rel,ps=word()
 for idx,par in enumerate(ps):
  for pic in par.findall('.//{*}blip'):
   path='word/'+rel[list(pic.attrib.values())[0]];n=tx(ps[idx+1]).split('\u3000')[0]
   yield idx,n,path,d.read(path)
