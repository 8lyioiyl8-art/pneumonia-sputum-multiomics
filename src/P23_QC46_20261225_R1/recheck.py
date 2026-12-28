from pathlib import Path
import os,sys,csv,hashlib,subprocess
assert os.environ['SLURM_JOB_ID']==os.environ['P23_QC_REVIEW_JOB']
def rows(k):return list(csv.DictReader(open('results/'+k+'.tsv'),delimiter='\t'))
assert len(rows('QCzero'))==60 and all(int(x['upQC2'])==0 for x in rows('QCzero'))
assert sum(int(z['cells'])for z in rows('identity'))==613585 and all(int(z['decimalDiff'])==0 for z in rows('identity'))
assert len(rows('comparisons'))==28 and all(float(z['betaB'])*float(z['betaC'])>0 for z in rows('comparisons'))
assert all( abs(float(z['deltaBC'])-float(z['shift']))<1e-10 for z in rows('comparisons'))
assert len(rows('mixed'))==7806
assert len(rows('overall'))==60 and len(rows('medical'))==12
assert len(rows('network'))==135 and all(max(float(z['d1']),float(z['d2']))<1e-8 for z in rows('network'))
assert len(rows('clinical_family'))==69243 and len(rows('families'))==5
assert len(rows('tripscope'))==6738
for k in ['archive','alignedrun','mixedrun','paired46run','distancerun','molecrun','clinicalrun','triplesrun','pairnetrun','clinical2run','last46run']:
 assert 'END '+k+' 0 ' in Path('status.txt').read_text()
def fmt(v):return ('%.3f'%float(v)).replace('-','−')
def q(v):return '＜0.001' if float(v)<.001 else ('%.4f'%float(v))
def interval(z,p,s,t):return fmt(z[p])+' ['+fmt(z[s])+', '+fmt(z[t])+']'
with open('results/wordrows.txt','w')as f:
 for z in rows('comparisons'):
  print('|'+z['id']+' · '+z['contrast']+'|'+interval(z,'betaB','lowerB','upperB')+'|'+interval(z,'betaC','lowerC','upperC')+'|'+q(z['qrepB'])+' / '+q(z['qrepC'])+'|',file=f)
 for z in rows('comparisons'):
  if float(z['q28'])<.05:print('|'+z['id']+' · '+z['contrast']+'|'+z['people']+' / '+z['stays']+'|'+interval(z,'shift','lo','hi')+'|'+q(z['q28'])+'|',file=f)
for k in ['features','points','clinical','triples','relations']: print(k,len(rows(k)))
print('zeros',sum(int(z['zero'])for z in rows('identity')),sum(int(z['positive'])for z in rows('identity')))
print('extra',[(z['ID'],z['upQC2'],z['upClin2'])for z in rows('features') if z['rep']=='True' and z['C2uniq']=='1'and int(z['upQC2'])>0])
print('clinical scope',[(z['id'],z['period']) for z in rows('clinical_family') if z['id']=='MN9894' and float(z['adjusted_q'])<.05])
print('stage',[(z['id'],z['contrast'])for z in rows('comparisons')if float(z['qrepB'])>.05])
print('peaks',len(set(z['id'] for z in rows('mixed') if z['set']=='before' and float(z['qrep'])<.05)))
print('newZero',[(z['ID'],z['B2uniq'],z['C2uniq'])for z in rows('QCzero') if z['fig2']=='True' or z['fig6f']=='True'])
print('QC46 FINAL CHECK SUCCESS')
