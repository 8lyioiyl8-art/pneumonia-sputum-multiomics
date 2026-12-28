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

def supplement():
 import numpy as np
 from PIL import Image
 root=Path('../P23_R9_20261225')
 code=root/'P23_R9_supp.py'
 ref=root/'ref.json'
 data=Path('../P23_S7_20261223_R1/out_D06levels.tsv.gz')
 assert hashf(root/'S14_w.png')=='30e37ae228a8e04fe9eb7aa6742a216debdfd67e07d574e24ed344e4c5fe793f'
 assert hashf(code)=='3993f06b79906e7051d7d7e22a9be1047591cf07a313b90f92396386420a0577'
 assert hashf(data)=='b69a00b7c94813da525e1e9c24c3b2767febd32013608531e12d8deee567498a'
 assert hashf(ref)=='93d47b938114c41b106766c7573798413ee0ba687b2cdb094e89ceba03fdae11'
 lines=code.read_text().splitlines()
 def segment(i,j):return '\n'.join(lines[i:j])+'\n'
 # Direct extraction of R9 S14 scene, including native dpi and final thumbnail size.
 scene=segment(0,13).replace("open('ref.json')","open('../P23_R9_20261225/ref.json')")+"rs=['R1','R2','R3']\n"+segment(24,25)+segment(49,86)+segment(112,114)+segment(117,119)+segment(278,283)+"  save(f,key)\nrender(14)\n"
 assert scene.count('份额')==2
 scene=scene.replace('份额','比例').replace(" im.thumbnail((745,880))"," mpl.rcParams['svg.fonttype']='none';f.savefig(key+'.svg',dpi=265,bbox_inches='tight',pad_inches=.15)\n im.thumbnail((745,880))")
 stage(scene,'FigS14.py')
 before=Image.open(root/'S14_w.png')
 after=Image.open('S14_w.png')
 assert after.mode==before.mode and after.size==before.size
 yy,xx=np.where(np.any(np.asarray(before)!=np.asarray(after),axis=-1))
 def box(y,x):return [int(x.min()),int(y.min()),int(x.max()),int(y.max()),len(x)]
 print('S14 all', box(yy,xx),flush=True)
 blocks=[]
 for l,t,r,d in [(1194,17,1262,59),(934,455,979,522)]:
  valid=(xx>=l)&(xx<=r)&(yy>=t)&(yy<=d)
  if np.any(valid):blocks.append(box(yy[valid],xx[valid]))
 print('S14 changed',blocks,flush=True)
 assert len(blocks)==2 and sum(r[-1] for r in blocks)==len(yy)
 s=Path('S14.svg').read_text()
 assert '最大贡献比例'in s and '比例中位数'in s and '份额'not in s
 for suffix,src in [('.png','S14_w.png'),('.pdf','S14.pdf'),('.svg','S14.svg')]:shutil.copyfile(src,'FigS14'+suffix)
 changes=json.loads(Path('changes.json').read_text())
 changes['FigS14']={'size':before.size,'areas':blocks,'diff':len(yy),'old':hashf(root/'S14_w.png'),'new':hashf('FigS14.png'),'inputs':{str(n):hashf(n) for n in (ref,code,data)}}
 Path('changesAll.json').write_text(json.dumps(changes,indent=2))
def word():
 assert hashf('WordParts.zip')=='12c8c00790364c4c7671bc2240a12fb876c824045d07548983ee2e96306957f7'
 assert hashf(m/'V4.docx')=='374f70d858a495d8bd07dad1b176edc22aa0f5e2ab97553ba5a21078aba6608e'
 ch={'word/media/image5.png':'Fig4.png','word/media/image21.png':'FigS14.png','word/media/image34.png':'P23_QS14.png'}
 with Z(m/'V4.docx')as z,Z('WordParts.zip') as u:
  cfg=json.loads(u.read('identity.json'))
  for name in ['R26saved','R27Full']:
   with Z(name+'.docx','w')as d:
    for k,(old,stamp,attr,system,ctype) in cfg.items():
     body=(z if k.startswith('word/media/') else u).read(k)
     assert sha(body)==old
     if k in ch and name=='R27Full':body=Path(ch[k]).read_bytes()
     inf=ZipInfo(k,date_time=tuple(stamp));inf.external_attr=attr;inf.create_system=system;inf.compress_type=ctype
     d.writestr(inf,body)
 with Z('R26saved.docx')as r,Z('R27Full.docx')as s:
  assert r.namelist()==s.namelist() and [k for k in r.namelist()if r.read(k)!=s.read(k)]==list(ch)
 print('DOCX',hashf('R26saved.docx'),hashf('R27Full.docx'))
def proof():
 from PIL import Image
 import numpy as np
 sys.path.insert(0,str(Path('../P23_R18_20261225_R1').resolve()))
 from base18 import render
 p=render('R27Full',grid=True)
 env=os.environ.copy()
 for k in ('LD_LIBRARY_PATH','PYTHONPATH','LD_PRELOAD'):env.pop(k,None)
 def renderone(n,j):
  cmd=['pdftoppm','-f',str(j),'-l',str(j),'-r','100','-singlefile',str(n)+'.pdf']
  y=sub.check_output(cmd,env=env)
  return np.asarray(Image.open(io.BytesIO(y))).copy()
 assert len(p)==61
 if Path('R27Full.txt').read_bytes()==(m/'V4.txt').read_bytes(): ref=m/'V4'
 else:
  p0=render('R26saved',grid=False)
  assert p0==p;ref='R26saved'
 print('page baseline',str(ref))
 changes={};checks=[]
 for j in range(1,62):
  x=renderone(ref,j);y=renderone('R27Full',j)
  assert x.shape==y.shape
  yy,xx=np.where(np.any(x!=y,axis=2))
  if len(yy):
   changes[j]=[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max()),len(yy)]
   print('page changes',j,changes[j])
   if j==24: assert np.ptp(xx)<55 and np.ptp(yy)<40
   elif j==52:
    blocks=[]
    for l,t,r,d in [(430,72,490,104),(358,197,394,249),(245,439,290,474)]:
     good=(xx>=l)&(xx<=r)&(yy>=t)&(yy<=d)
     if np.any(good):blocks.append([int(xx[good].min()),int(yy[good].min()),int(xx[good].max()),int(yy[good].max()),int(good.sum())])
    print('p52 regions',blocks)
    assert len(blocks)==3 and sum(r[-1]for r in blocks)==len(yy)
    changes[j]=blocks
   else: raise ValueError(j)
   Image.fromarray(y).save('proofFull'+str(j)+'.png')
  checks.append([j,sha(x.tobytes()),sha(y.tobytes()),len(yy)])
 assert list(changes)==[24,52]
 Path('check-full.json').write_text(json.dumps(dict(base=str(ref),pages=checks,diff=changes),indent=1))
 Path('word-Fullhashes.json').write_text(json.dumps({h:hashf(h)for h in ['R26saved.docx','R27Full.docx','R27Full.pdf','R27Full.txt']},indent=1))
 print('PAGE CHECK OK',len(p))
def output():
 import glob
 with Z('FullOutput.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in ['FigS14.py','FigS14.png','FigS14.svg','FigS14.pdf','S14.png','Fig4.png','Fig4.pdf','Fig4.svg','P23_QS14.png','P23_QS14.pdf','P23_QS14.svg','Fig4.py','S14.py','panel.py','R27Full.pages','R27Full.txt','TV.tsv','4c_directions.tsv','4c_shares.tsv','4c_restrictions.tsv']+glob.glob('*.json')+glob.glob('proofFull*.png')+glob.glob('*-label.png')+glob.glob('viewR27Full_*.jpg'):
   if Path(f).is_file():z.write(f)
 print('output',hashf('FullOutput.zip'),flush=True)
if __name__=='__main__':
 supplement()
 word()
 proof()
 output()

