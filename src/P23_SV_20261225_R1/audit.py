exec(open('common.py').read())
refs=table('P23_Q6f_key.tsv')
raw=P/'02_RawData/_metadata'
from zipfile import ZipFile
import re
files=list(raw.glob('*'))+list(Path().glob('*.docx'))+list(Path().glob('*.zip'))+list(Path().glob('*.tsv'))+inputs+[B/'matches.pkl',E/'private_pairs.pkl',E/'private_long.pkl',D/'P23_103_20261224_R1'/'Full.zip',D/'P23_103_20261224_R1'/'Support.zip']
hsh={x[:64]for x in Path('P23_R16_20261225.sha256').read_text(encoding='utf-8-sig').splitlines()}
rec=[]
for f in files:
 if f.is_file():
  sig=sha(f);rec.append([f.name,f.stat().st_size,sig,sig in hsh,ZipFile(f).testzip() or 'ok' if f.suffix in ['.docx','.xlsx','.zip'] else 'plain'])
save(pd.DataFrame(rec,columns='name bytes sha256 R16_manifest CRC'.split()),'E01_inputs')
def rd(k):return table(E/('out_'+k+'.tsv.gz'))
rr=[]
for k in 'overall matched paths mapped categories protein labs sensitivity audit'.split():
 z=rd(k)
 for nm,g in z.groupby('family'):
  q=bh(g.p);rr.append([k,nm,len(q),g.p.count(),(q<.05).sum(),(g.q<.05).sum(),np.nanmax(abs(q-g.q)),np.isclose(q,g.q,equal_nan=True).all()])
save(pd.DataFrame(rr,columns='source family n estimable new05 old05 maxerr equal'.split()),'E02_FDR')
print('FDR',len(rr),sum(not k[-1]for k in rr))
z=rd('paths_extended');print(z.query("family=='added' and full_q<0.05")[['feature','y','path','beta','full_q']])
print('237',rd('mapping_237').status.value_counts())
for k in ['wild','audit','review','mapping_237','discordant','bands']:
 z=rd(k); save(z,'E_'+k)
print('R16',[(r[0],r[3])for r in rec if r[3]])
q=table('P23_Q_values.tsv');qq=q[q.iloc[:,0]=='6f']
x=refs.copy();x['xy_ok']=np.isclose(qq.iloc[:,5].astype(float).values,x.iloc[:,10])&np.isclose(qq.iloc[:,6].astype(float).values,x.iloc[:,12])
print('q6f',x.xy_ok.sum(),x.shape)
save(x.groupby(['位置','分析','分组']).agg(rows=('关联1','size'),left=('关联1','nunique'),right=('关联2','nunique'),checked=('xy_ok','sum'),nmin=('共同标本数组或份','min'),nmax=('共同标本数组或份','max')).reset_index(),'E03_fig6')
from xml.etree import ElementTree as ET
doc=ET.fromstring(ZipFile(next(Path().glob('*R16.docx'))).read('word/document.xml'))
paras=[''.join(t.text or '' for t in p.findall('.//{*}t'))for p in doc.findall('.//{*}p')]
for p in paras:
 if re.match(r'^(\[?1\]?[\.\s]|[1-9]\..*(MP3461|MN9894))',p) or ('用药' in p and 'MN' in p) or '白细胞' in p and '57' in p:print('TXT',p[:320])
print('refs',sum('doi' in p.lower() for p in paras))
print('refkeys',str(json.loads(next(Path().glob('*文献*.json')).read_text(encoding='utf-8-sig')))[:340])
print('p23',[(x.name)for x in (D/'P23_QC3_20261224_R1').glob('*tsv')])
