from pathlib import Path as P
import hashlib,sys,csv,re,io,json,collections,gzip,os,pickle,pickletools
base=P.cwd().parents[2]
wk=base/'06_Process/work'
s7=wk/'P23_S7_20261223_R1';s10=wk/'P23_103_20261224_R1';sv=wk/'P23_SV_20261225_R1';d01=wk/'P23_iMeta_20261226_R32_D01';d02=wk/'P23_iMeta_20261226_R32_D02'
def keys(f,pat,limit=225):
 for i,x in enumerate(f.read_text(encoding='utf-8',errors='ignore').splitlines(),1):
  u=re.search(pat,x,re.I)
  if u:print(f.name,i,x[max(0,u.start()-90):max(0,u.start()-90)+limit])
R=base.parent/'shared/06_Process/work/inputs_R12/COMMON_MATRIX_BUNDLES'

B=R.parent
D=base/'05_Audit_Code'/'audit'
def read(f):return json.loads(f.read_bytes())
def sh(f):return hashlib.sha256(f.read_bytes()).hexdigest()
full='p23_bracken_bounded_record_review_20261208_R1/all585_existing_bracken_gate_and_runtime_readback.json'
clo='p23_fact_source_closure_20261207_R11/P23_actual_processing_source_closure.json'
arch=next((v for v in [D,wk,base/'05_Audit_Code'/'evidence'] if (v/full).is_file()),D)
src=next((v for v in [D,wk,base/'05_Audit_Code'/'evidence'] if (v/clo).is_file()),D)
pins=read(wk/'P23_R5_pins_70000003_SERVER_ONLY.json')

s=read(arch/full);l=s['libraries'][0];lib=l['library_id'];d=B/'COMMON_NONHOST'/('NONHOST_'+lib)/'product'

import pandas as pd
f=s7/'brack.pkl'
b=f.read_bytes()
assert sh(f)=='00204d8b043faa8378b1c32874c9d72e077211d1d38c6423a790af25d1cb1e55'
class Checked(pickle.Unpickler):
 def find_class(self,m,n):
  if m.split('.')[0] not in ['pandas','numpy'] and (m,n)!=('builtins','slice'):raise ValueError(m,n)
  return super().find_class(m,n)
extra,tab=Checked(io.BytesIO(b)).load()
assert len(tab)==tab.i.nunique()==552
assert sh(arch/full)=='915d67274809dac624120d8a74e0ca7093693e688ccee9cec7313455dd40ed0a'
assert sh(src/clo)=='708709309640fda1e55fd294b6b434dbe29311e8d87e6fc8c216ac0be9fe3160'
f1=base/'03_Results/Tables'/'P23_Figure1f_source_20261212_R52_R2.tsv'
assert sh(f1)=='af0286ae7054164338d167d8447b5619eb3dfd337f87038f9a38d47b13da5ea5'
rows=list(csv.DictReader(f1.open(encoding='utf-8-sig'),delimiter='\t'))
cl=sorted(read(src/clo)['libraries'],key=lambda x:x['detection_id'])
hist={x['library_id']:x for x in s['libraries']}
assert len(cl)==len(hist)==len(rows)==585 and set(pins)==set(hist)
rank={q['library_id']:(i,w) for i,(q,w) in enumerate(zip(cl,rows),1) if w['longitudinal_sputum']=='True' or w['group']=='Pneumonia throat'}
assert len(rank)==552 and set(rank)=={i.replace('-','_')for i in tab.i}
v1=pd.read_csv(s7/'out_B01.tsv.gz',sep='\t')
y=tab.groupby(['site','rnd']).micro.describe().reset_index()
assert list(y.columns)==list(v1.columns)
for c in y.columns[2:]:
 assert all(abs(v-r)<=max(0.0000001,abs(r)*5.1e-10) for v,r in zip(y[c],v1[c])),c
out=[];receipts=[];mapping=[]
tab['sort']=tab.i.map(lambda i:rank[i.replace('-','_')][0])
for n,x in enumerate(tab.sort_values(['site','rnd','sort']).itertuples(),1):
 lib=x.i.replace('-','_'); ix,r=rank[lib];row=hist[lib];assert ix==int(r['source_library_index'])
 assert (x.site=='sputum')==(r['group']=='Sputum')==row['main340']
 name='L%03d'%n
 fq=next(k for k in row['evidence'] if k['path'].endswith('.fastp.json')); hq=row['posthost_qc']['descriptor']
 fp=P(fq['path']);qp=P(hq['path']);sd=qp.parent
 log=sd/(lib+'.host_remove.log');js=sd/(lib+'.host_remove_summary.json')
 fs=read(fp)['summary'];q=read(qp);h=read(js)
 v,t=fs['before_filtering'],fs['after_filtering']
 assert q==row['posthost_qc']['content'] and q['library_id']==lib and fs==row['fastp_summary']
 assert q['clean_reads']==t['total_reads']==int(r['clean_reads']) and q['nonhost_reads']==int(r['nonhost_reads'])
 assert h['selection_rule']=='both_read_and_mate_unmapped' and h['retained_pairs']==q['nonhost_pairs'] and h['retained_pairs']*2==q['nonhost_reads']
 logs=log.read_text(errors='replace')
 pct=re.findall(r'([0-9.]+)% overall alignment rate',logs)
 assert len(pct)==1 and int(re.findall(r'(\d+) reads; of these:',logs)[0])*2==q['clean_reads']
 assert abs(1-q['nonhost_reads']/q['clean_reads']-q['fraction_removed_by_host_filter'])<1e-10
 hashes=[sh(ff)for ff in [fp,log,js,qp]]
 assert hashes[0]==fq['sha256'] and hashes[-1]==hq['sha256']
 assert x.micro>0 and int(x.micro)==x.micro
 out.append([name,x.site,x.rnd,v['total_reads'],v['total_bases'],t['total_reads'],t['total_bases'],t['q30_rate'],float(pct[0])/100,q['nonhost_reads'],q['fraction_removed_by_host_filter'],int(x.micro)])
 receipts.append([name]+hashes)
 mapping.append([name,ix,lib,str(fp),str(log),str(qp)])
 if n%100==0:print('checked',n)
def save(f,cols,rows):
 with open(f,'x',encoding='utf-8',newline='')as fp:
  w=csv.writer(fp,delimiter='\t',lineterminator='\n');w.writerow(cols);w.writerows(rows)
 print(f,len(rows),sh(P(f)))
save('Restricted_link_SERVER_ONLY.tsv',['code','source_library_index','library','fastp','log','posthost'],mapping)
save('checksums.tsv',['code','fastp_sha256','bowtie2_log_sha256','pair_summary_sha256','posthost_sha256'],receipts)
save('S8c.tsv',['code','specimen','visit','raw_reads','raw_bases','clean_reads','clean_bases','clean_q30','overall_alignment_rate','nonhost_reads','removed_fraction','bracken_micro_reads'],out)
print('B01 exact group match with report precision in 6 x 8 cells',sh(s7/'out_B01.tsv.gz'))


for i in ("S8c.tsv","checksums.tsv"):
 assert P(i).read_bytes()==(wk/"P23_iMeta_20261226_R32_D03"/i).read_bytes()
print("552 sources align")
