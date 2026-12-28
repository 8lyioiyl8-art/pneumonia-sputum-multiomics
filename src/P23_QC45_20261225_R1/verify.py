from pathlib import Path
import csv,os,hashlib,zipfile
assert os.getenv('SLURM_JOB_ID')
def H(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
 with open(p,encoding='utf-8-sig')as f:return list(csv.DictReader(f,delimiter='\t'))
def rows(k):return read('results/'+k+'.tsv')
p=Path('../../../02_RawData/_metadata/ASSAY91004-代谢-SITE-批次矫正质控.rar')
assert H(p)==H('source.rar')=='8e2588c4e3aa1d04e16cf303a623af1ba55f2e4a472eb0a4dd38c04150f2cd80'
sv=Path('../P23_SV_20261225_R1')
qc=Path('../P23_QC3_20261224_R1')
s8=Path('../P23_S8_20261223_R1')
s7=Path('../P23_S7_20261223_R1')
pool=Path('../P23_S7_pool_20261223_R1')
orig=Path(__import__('os').environ['P23_DATA_HOME'])/'inputs/assays/metabolomics/sputum/ASSAY91004/Report'
r16=next(sv.glob('P23_中文*R16.docx'))
print(H(r16))
assert H(r16)=='2f09f9473c8608f4dbae1b914e4c6581f65e1a40012e5b8c6e5122b374dcc810'
assert H(orig/'metabolomics_merge_data_raw_unfiltered_filtered.xlsx')=='bb7f899cfb3773c90ec9b3c6312c65b88d9f7657ae07ce01cec60335133b1f24'
x=[p,r16,sv/'report.docx',orig/'metabolomics_merge_data_raw_unfiltered_filtered.xlsx',Path('../../../05_Audit_Code/audit/P23_QC3_20261224_R1_archive_original.docx'),qc/'report.md',qc/'P23_QC3_20261224_R1_check.py',qc/'safe.sh',s7/'assoc.py',s7/'POSM01.tsv',s7/'NEGM01.tsv',pool/'pool.pkl',pool/'out_M08.tsv.gz',pool/'out_groupHitsH03.tsv.gz',pool/'out_groupHitsH05.tsv.gz',s8/'freeze.json',s8/'P23_S8_matched_R1.py',s8/'private_pairs.pkl',s8/'private_long.pkl']
for s in (qc/'hashes.txt').read_text().splitlines():
 h,k=s.split('  ',1)
 if Path(k).is_file():
  assert H(k)==h
  x.append(Path(k))
for f in ['A07','A10','B03','C01','C03','C07','C12','D08','D16','D18','E13','E17','F03']:
 x.extend((sv/'res').glob(f+'*tsv'))
for s in Path('archive.tsv').read_text().splitlines():
 h,k=s.split('  ',1);assert H(k)==h
assert len(Path('archive.tsv').read_text().splitlines())==26
Path('inputs.sha256').write_text('\n'.join(H(k)+'  '+str(k)for k in x)+'\n')
assert len(rows('allcheck'))==1645 and len(rows('review'))==100
assert len(rows('delta'))==54 and len(rows('strict'))==30 and len(rows('batch'))==18
assert all(t['status']=='ok' for t in rows('delta')+rows('strict'))
assert all(float(t['lo'])<0<float(t['hi']) for t in rows('delta')+rows('strict') if t['x']=='tv')
assert len(rows('paired'))==84 and len(rows('shift'))==84
z={(t['ID'],t['contrast']):t for t in rows('paired') if t['batch']=='0'}
for r in rows('shift'):
 e=z[(r['ID'],r['contrast'])]
 assert int(r['stays'])==int(e['observed'])
 assert abs(float(r['beta'])-dict(pre=float(e['mean_pre']),post=float(e['mean_post']),shift=float(e['mean_post'])-float(e['mean_pre']))[r['type']])<1e-9
assert sum(int(k['rows'])for k in rows('nodes'))==135
assert all(float(v['mean_pre'])*float(v['mean_post'])>0 for v in z.values())
v0=read(next((sv/'res').glob('D16*tsv')))
for v in rows('batch'):
 if v['family']=='batch' and v['x'] in ('bc','fc'):
  old=next(r for r in v0 if r['test'].startswith('第一' if v['test']=='1' else '第二')and r['x']==v['x'] and r['y']==v['y'])
  assert abs(float(old['beta'])-float(v['beta']))<1e-8
print('Verified raw, completed 26, inputs',len(x), '8 batch slopes and all tables')
