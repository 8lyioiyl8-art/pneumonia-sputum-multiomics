import zipfile,hashlib,sys,os,shutil,json,re,io,subprocess as sub
from pathlib import Path
from zipfile import ZipFile as Z, ZipInfo
assert os.environ.get('SLURM_JOB_ID')
a=Path('../P23_R17_4c_20261225_L01')
b=Path('../P23_R17_20261225_R1')
m=Path('../P23_R26_20261226_R1')
def sha(x):return hashlib.sha256(x).hexdigest()
def hashf(x):return sha(Path(x).read_bytes())
def stage(code,f):
 Path(f).write_text(code,encoding='utf8')
 scope={'__file__':f,'__name__':'__main__'}
 exec(compile(code,f,'exec'),scope,scope)
def drawings():
 # Reuse the two archived plot sources. Do not execute any section for other panels or change any data.
 for nm in ['panel.py']:shutil.copyfile(a/nm,nm)
 shutil.copyfile(b/'TV.tsv','TV.tsv')
 orig=(a/'redraw.py').read_text()
 v=orig[:orig.index("for tag,kw in [('Fig4c'")]
 assert v.count('份额')==1
 v=v.replace('首位排名与全部菌种的贡献份额','首位排名与全部菌种的贡献分布')
 v+="for ext in ['png','pdf','svg']:fig.savefig('Fig4.'+ext,dpi=400)\nplt.close(fig)\n"
 stage(v,'Fig4.py')
 orig=(b/'plots.py').read_text()
 v=orig[:orig.index("def ga():")]+orig[orig.index("start('S14',209);"):].split('check(axes);end()',1)[0]+"check(axes);end()\n"
 assert v.count('份额')==1
 stage(v.replace('通路总丰度相近时，菌种贡献份额的变化','通路总丰度相近时，菌种贡献分布的变化'),'S14.py')
 for f in ['align0.json','align1.json','P23_QS14_align0.json']:
  assert Path(f).exists()
 for f in ['4c_directions.tsv','4c_shares.tsv','4c_restrictions.tsv']:assert hashf(f)==hashf(a/f)
def compare():
 import numpy as np
 from PIL import Image
 info={}
 for old,now,x1,x2 in [(a/'Fig4','Fig4',414,439),(b/'P23_QS14','P23_QS14',122,146)]:
  before=Image.open(old.with_suffix('.png'))
  after=Image.open(now+'.png')
  assert before.mode==after.mode=='RGBA' and before.size==after.size
  arr=np.any(np.asarray(before)!=np.asarray(after),axis=-1)
  yy,xx=np.where(arr)
  dim=[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max())]
  print('DIFF',now,dim,len(yy),flush=True)
  # Per-character test in original 400 dpi canvas.
  assert dim[0]>x1*400/72 and dim[2]<x2*400/72 and dim[1]>4*400/72 and dim[3]<20*400/72
  s0=old.with_suffix('.svg').read_text();s1=Path(now+'.svg').read_text()
  assert s0.count('份额')==1 and '份额' not in s1
  def canonical(s):
   s=re.sub(r'<dc:date>[^<]*</dc:date>','',s)
   ids={}
   def uniq(k):
    v=k.group(0)
    if v not in ids:ids[v]=str(len(ids))
    return 'unique'+ids[v]
   return re.sub(r'\b[mp][0-9a-f]{10}\b',uniq,s)
  if canonical(s0.replace('份额','分布'))!=canonical(s1):
   import difflib
   print('svg-diff',list(difflib.unified_diff(canonical(s0.replace('份额','分布')).splitlines(),canonical(s1).splitlines()))[:8])
  assert canonical(s0.replace('份额','分布'))==canonical(s1)
  info[now]={'size':before.size,'rect':dim,'diff':len(yy),'old':hashf(old.with_suffix('.png')),'new':hashf(now+'.png'),'vector':'identity except 2 glyphs and metadata'}
  # Verification crops only, never used for document insertion.
  after.crop((1610 if now=='Fig4' else 0,0,after.width if now=='Fig4' else 1340,158)).save(now+'-label.png')
 Path('changes.json').write_text(json.dumps(info,indent=2))
def word():
 assert hashf('WordParts.zip')=='12c8c00790364c4c7671bc2240a12fb876c824045d07548983ee2e96306957f7'
 assert hashf(m/'V4.docx')=='374f70d858a495d8bd07dad1b176edc22aa0f5e2ab97553ba5a21078aba6608e'
 ch={'word/media/image5.png':'Fig4.png','word/media/image34.png':'P23_QS14.png'}
 with Z(m/'V4.docx')as z,Z('WordParts.zip') as u:
  cfg=json.loads(u.read('identity.json'))
  for name in ['R26full','R27']:
   with Z(name+'.docx','w')as d:
    for k,(old,stamp,attr,system,ctype) in cfg.items():
     body=(z if k.startswith('word/media/') else u).read(k)
     assert sha(body)==old
     if k in ch and name=='R27':body=Path(ch[k]).read_bytes()
     inf=ZipInfo(k,date_time=tuple(stamp));inf.external_attr=attr;inf.create_system=system;inf.compress_type=ctype
     d.writestr(inf,body)
 with Z('R26full.docx')as r,Z('R27.docx')as s:
  assert r.namelist()==s.namelist() and [k for k in r.namelist()if r.read(k)!=s.read(k)]==list(ch)
 print('DOCX',hashf('R26full.docx'),hashf('R27.docx'))
def proof():
 from PIL import Image
 import numpy as np
 sys.path.insert(0,str(Path('../P23_R18_20261225_R1').resolve()))
 from base18 import render
 p=render('R27',grid=True)
 env=os.environ.copy()
 for k in ('LD_LIBRARY_PATH','PYTHONPATH','LD_PRELOAD'):env.pop(k,None)
 def renderone(n,j):
  cmd=['pdftoppm','-f',str(j),'-l',str(j),'-r','100','-singlefile',str(n)+'.pdf']
  y=sub.check_output(cmd,env=env)
  return np.asarray(Image.open(io.BytesIO(y))).copy()
 assert len(p)==61
 if Path('R27.txt').read_bytes()==(m/'V4.txt').read_bytes(): ref=m/'V4'
 else:
  p0=render('R26full',grid=False)
  assert p0==p;ref='R26full'
 print('page baseline',str(ref))
 changes={};checks=[]
 for j in range(1,62):
  x=renderone(ref,j);y=renderone('R27',j)
  assert x.shape==y.shape
  yy,xx=np.where(np.any(x!=y,axis=2))
  if len(yy):
   changes[j]=[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max()),len(yy)]
   print('page changes',j,changes[j])
   assert j in (24,52) and np.ptp(xx)<55 and np.ptp(yy)<40
   Image.fromarray(y).save('word'+str(j)+'.png')
  checks.append([j,sha(x.tobytes()),sha(y.tobytes()),len(yy)])
 assert list(changes)==[24,52]
 Path('check-pages.json').write_text(json.dumps(dict(base=str(ref),pages=checks,diff=changes),indent=1))
 Path('word-hashes.json').write_text(json.dumps({h:hashf(h)for h in ['R26full.docx','R27.docx','R27.pdf','R27.txt']},indent=1))
 print('PAGE CHECK OK',len(p))
def output():
 import glob
 with Z('Output.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in ['Fig4.png','Fig4.pdf','Fig4.svg','P23_QS14.png','P23_QS14.pdf','P23_QS14.svg','Fig4.py','S14.py','panel.py','R27.pages','R27.txt','TV.tsv','4c_directions.tsv','4c_shares.tsv','4c_restrictions.tsv']+glob.glob('*.json')+glob.glob('word*.png')+glob.glob('*-label.png')+glob.glob('viewR27_*.jpg'):
   if Path(f).is_file():z.write(f)
 print('output',hashf('Output.zip'),flush=True)
if __name__=='__main__':
 drawings()
 compare()
 word()
 proof()
 output()

