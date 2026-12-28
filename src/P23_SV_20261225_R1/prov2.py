exec(open('common.py').read())
import xml.etree.ElementTree as et,re
def paras(z):
 w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
 return [''.join(k.text or '' for k in p.iter(w+'t')) for p in et.fromstring(zipfile.ZipFile(z).read('word/document.xml')).iter(w+'p')]
p0=paras(next(Path().glob('*R16.docx')))
for p in p0:
 if any(x in p for x in ['1.057','11名患者','107名','−0.818','阶段内','明确无','无基础疾病','入院前','WBC','Shannon指数与','伦理','回溯']) and len(p)>18:print("TEXT",p[:340])
print('refs',[p[:120] for p in p0 if '10.1016/S1473' in p][:1])
j=json.loads(next(Path().glob('*R3.json')).read_text(encoding='utf-8-sig'))
ref={str(x['doi']).lower():x for x in j}
s0=table(next(Path().glob('*段落*tsv')))
rr=[]
for p in p0:
 m=re.search(r'10\.\d{4,9}/[^\s]+',p)
 if m:
  k=m.group().lower().rstrip('.。，'); item=ref.get(k,{})
  rr.append([p[:6],k,item.get('n'),item.get('id'),k in s0.DOI.str.lower().tolist(),p])
print('refsN',len(rr),len(ref),sum(bool(x[2]) for x in rr),sum(x[4]for x in rr))
save(pd.DataFrame(rr,columns='no doi auditID PMID discussion citation'.split()),'E07_refs')
for z in [zf,zipfile.ZipFile(D/'P23_103_20261224_R1'/'Full.zip'),zipfile.ZipFile(D/'P23_103_20261224_R1'/'Support.zip')]:
 print('ZIP',len(z.namelist()),[x for x in z.namelist() if re.search('S31/|Index.xlsx|V4.xlsx|S37k|S42f',x)][:8])
rr=[]
for name in zf.namelist():
 if name.endswith('xlsx'):
  ts=et.fromstring(zipfile.ZipFile(io.BytesIO(zf.read(name))).read('xl/workbook.xml'))
  for i in ts.iter():
   if i.tag.endswith('}sheet'):rr.append([name,i.attrib['name']])
print('sheet',len(rr),[x for x in rr if '31' in x[1]])
save(pd.DataFrame(rr,columns=['file','sheet']),'E08_sheets')
print('H12obs',list(np.load(J/'obsH12.npz')))
print('S7',[f.filename for f in zf.infolist() if 'S7' in f.filename][:6])
w=table(B/'history_per_admission_private.tsv')
print('HIST',list(w),w[w.admission_id.isin(firstids)].groupby(['state','group']).size().to_dict())
print('HIST2',pd.crosstab(w.state,w.admission_id.map(h['main']['count']).fillna(-1).clip(upper=2)))
print('hold',list(old('S37k')),old('S37e').head(1).to_dict('records'))
