"""Create aggregate worksheets from the authorized coded workbooks.
Run only in an approved data environment. No participant keys are exported.
"""
from pathlib import Path as P
from collections import Counter,defaultdict
import csv,json,statistics as stats
import openpyxl as xl
def read(t):
 it=iter(t.values);h=next(it)
 return [dict(zip(h,r)) for r in it]
def flag(r,k):
 v=r[k]
 assert v in ('True','False',0,1,True,False)
 return str(v) in ('True','1')
def nuniq(a,k):return len({r[k]for r in a})
def group(a,key):
 g=defaultdict(list)
 for r in a:g[key(r)].append(r)
 return g
def sel(a,k,v):return [r for r in a if r[k]==v]
def public():
 B={};D={};Y={}
 with open('worksheet_inputs.tsv',encoding='utf-8-sig')as f:
  for rec in csv.DictReader(f,delimiter='\t'):
   s=rec['Worksheet'];fn=rec['Workbook']
   if fn not in B:B[fn]=xl.load_workbook(fn,read_only=True,data_only=True)
   D[s]=read(B[fn][s])
   assert len(D[s])==int(rec['Records'])
 def tab(s,h,rows,description):
  assert rows and all(len(x)==len(h) for x in rows),s
  Y[s]={'values':[h]+rows,'description':description}
 a='S35a_Trajectories';seq=D[a];c=Counter(x['k'] for x in seq)
 assert c=={0:58,1:13,2:10,3:8,4:9}
 tab(a,['Dominance pattern','Admissions','Of 98 (%)','Definition'],[[lab,n,round(n/98*100,1),detail]for lab,n,detail in [
 ('Persistence',c[0],'The same species ranked first at R1, R2 and R3.'),
 ('Single replacement',c[1]+c[2],f"{c[1]} between R1 and R2 and {c[2]} between R2 and R3."),
 ('Return',c[3],'The species dominant at R1 regained first rank at R3.'),
 ('Consecutive replacements',c[4],'A different species ranked first at each time point.')]],'Dominant species across three time points in 98 admissions of 88 patients. Percentages are rounded independently.')
 a='S35b_Pairs';h=['Interval','Dominance','Distance','Pairs','Group (%)','With value','Q1','Median','Q3'];out=[]
 assert nuniq(D[a],'sequence')==121
 for k in (12,23,13):
  for i in (0,1):
   subs=sel(sel(D[a],'gap',k),'switch',i)
   for field,lab in [('bc','Composition'),('fc','Function'),('POS','Metabolome (POS)'),('NEG','Metabolome (NEG)')]:
    x=[r[field] for r in subs if type(r[field]) in (int,float)]
    v=stats.quantiles(x,n=4,method='inclusive')
    out.append([f'R{k//10}–R{k%10}',('Retained','Changed')[i],lab,len(subs),round(100*len(subs)/len(sel(D[a],'gap',k)),1),len(x),*[round(j,6) for j in v]])
 tab(a,h,out,'317 pairs from 121 admissions. Percentages use each interval as the denominator. Groups recur for four distances. Quartiles use available values and linear interpolation.')
 b5=B['V5_S35-S42.xlsx'];b6=B['V6_Additional_results.xlsx']
 a='S36a_Self_comparisons'
 fields=['patients','same','switch','higher','beta','lower','upper','p','q']
 assert nuniq(D[a],'sequence')==23
 out=[[dict(lead='Leading contributor replacement',tv='Contribution distance',bc='Species composition',fc='Functional profile',POS='Metabolome (POS)',NEG='Metabolome (NEG)')[r['y']]]+[r[k] for k in fields] for r in read(b5['S36b_discordant'])if r['y'] in ('lead','tv','bc','fc','POS','NEG')]
 tab(a,['Measure','Patients','Retained','Changed','Higher (n)','Difference','95% CI low','95% CI high','P','q'],out,'23 patients. Means for retained and changed dominant species, count higher during change, and paired differences from S36b. Row 1 is a proportion, rows 2–6 are distances.')
 a='S38a_Distances'
 tab(a,['Microbial profile','Mode','Admissions','Patients','Slope','95% CI low','95% CI high','P','q'],[[r['layer'].title()]+[r[k] for k in ('mode','n','patients','beta','lower','upper','p','q')]for r in read(b5['S38b_Comparisons']) if r['set']=='same_admission_difference'],'Within-admission differences in distances (R2–R3 minus R1–R2). The four models use overlapping admission sets. See S38b for the full results.')
 def counts(g):return [len(g),nuniq(g,'person'),nuniq(g,'episode'),sum(flag(r,'robust')for r in g),sum(flag(r,'mag')for r in g),sum(flag(r,'robust')and flag(r,'mag')for r in g)]
 a='S37d';out=[]
 for f,g in sorted(group(D[a],lambda r:r['f']).items()):
  ps={(x['A'],x['B']) for x in g}
  out.append([f]+counts(g)+[sum(flag(x,k) for x in g) for k in ('strict','clear','cov')]+[len(ps),sum((q,p)in ps for p,q in ps)//2])
 assert [sum(r[k] for r in out)for k in (7,8,9)]==[1193,1435,1381]
 assert len(out)==256 and sum(r[1] for r in out)==2517 and sum(r[-1]>0 for r in out)==127
 assert sum(r[4] for r in out)==345 and sum(r[6]for r in out)==21
 tab(a,['Pathway','Events','Patients','Admissions','Strict 3','MAG','All 4','Ratio','Gap','Coverage','Directions','Bidirectional pairs'],out,'2,517 events in 78 patients and 85 admissions. Counts overlap across pathways. Directions count ordered species pairs. See S37f for contributors and direction, and Notes for restrictions.')
 a='S37g';out=[]
 for f,g in sorted(group(D[a],lambda r:r['f']).items()):
  ab=sum(x['A'].startswith('Acinetobacter')for x in g)
  out.append([f]+counts(g)+[ab,len(g)-ab])
 assert len(out)==5 and sum(r[5]for r in out)==2 and sum(r[6]for r in out)==0
 tab(a,['Pathway','Events','Patients','Admissions','Strict 3','MAG','All 4','AB to CS','CS to AB'],out,'36 events in seven patients. AB denotes A. baumannii and CS denotes C. striatum. Direction columns count events. See Notes for restrictions and S37h for patient counts.')
 a='S37j';out=[]
 for k,g in group(D[a],lambda r:r['person']).items():
  g=sorted(g,key=lambda r:r['R'])
  label={(187,214,198):'P01',(176,143,120):'P06',(216,179,165):'P02'}[tuple(round(r['total']*1e6) for r in g)]
  for x in g:out.append([label,'R'+str(x['R']),round(x['total']*1e6)]+[round(x[k]*100,1) for k in ('AB','CS','other')])
 out.sort(key=lambda x:(['P01','P06','P02'].index(x[0]),x[1]))
 assert len(out)==9
 tab(a,['Figure 4c case','Visit','Total (×10⁻⁶)','A. baumannii (%)','C. striatum (%)','Other species (%)'],out,'Peptidoglycan precursor biosynthesis III. Total relative abundance and percentages of the attributed component use Figure 4c labels and precision. Percentages are rounded separately.')
 a='S20_Paired_detection';out=[]
 for k in (12,23):
  g=sel(D[a],'gap',k)
  for field,lab in [('neither','Neither'),('lost','Earlier only'),('gained','Later only'),('detected_both','Both'),('attributed_both','Both with attribution')]:
   vals=[r[field] for r in g]
   out.append([f'R{k//10}–R{k%10}',lab,len(g),sum(vals),*stats.quantiles(vals,n=4,method='inclusive')])
 tab(a,['Interval','Detection','Specimen pairs','Pathway comparisons','Q1','Median','Q3'],out,'Pathway counts per pair in 209 adjacent pairs from 102 patients. Both with attribution is a subset of Both. Quartiles use linear interpolation. Pair counts recur by detection category.')
 a='S35_Sequences';out=[]
 for r in read(b6['S35_Margin_rules']):
  out.append([{'full':'All','clear':'Margin >5 pp','first':'First admission','equal':'Patient weighted'}[r['rule']],{'all':'Consecutive','same':'Persistence','early':'Single, R1–R2','late':'Single, R2–R3','return':'Return'}[r['group']]]+[r[k] for k in ('stays','people','total','patients','fraction')])
 tab(a,['Rule','Pattern','Admissions','Patients','All admissions','All patients','Proportion'],out,'98 admissions. The margin rule requires a gap above five percentage points at every time point. Patient weighting gives equal weight to each patient. See S35_Margin_rules.')
 a='S37_Influence';out=[]
 for k,lab in [('any','All pairs'),('focus','Focal pair'),('five','Five pathways'),('other','Other pairs')]:
  g=sel(D[a],'scope',k)
  for field,measure in [('events','Events'),('patients','Patients'),('paths','Pathways'),('bidir_paths','Bidirectional pathways'),('return_paths','Reversal pathways'),('return_people','Patients with reversals'),('returns','Reversals')]:
   x=[r[field]for r in g]
   out.append([lab,measure,len(g),min(x),stats.median(x),max(x)])
 tab(a,['Scope','Measure','Omissions','Minimum','Median','Maximum'],out,'171 leave-one-patient-out evaluations across four overlapping sets. Values are counts after each omission. The focal pair comprises A. baumannii and C. striatum.')
 a='S37_Patient_counts';z=D[a]
 f=next(r for r in read(b6['S37_Eligibility_rules'])if r['scope']=='focus' and r['rule']=='base')
 out=[['Patients',len(z)],['Replacements',sum(r['n']for r in z)],['Pathways',f['paths']],['Bidirectional pathways',f['bidir_paths']],['Pathways with within-admission reversals',f['return_paths']],['Reversals',sum(x['returns'] for x in z)],['Patients with reversals',sum(x['returns']>0 for x in z)],['Replacements in batch 2',sum(x['n'] for x in z if x['batch']=='Batch 2')],['Reversals in batch 2',sum(x['returns']for x in z if x['batch']=='Batch 2')],['Largest number of reversals in one patient',max(x['returns']for x in z)]]
 assert [r[1]for r in out]==[14,214,60,46,35,41,4,210,41,31]
 tab(a,['A. baumannii and C. striatum','Count'],out,'Figure 4c. A reversal comprises two replacements in a pathway within an admission. The counts for batch 2 and the individual maximum are subsets of the totals.')
 a='S40_Pairs';out=[]
 for r in read(b6['S40_Retained_species']):
  if r['test']!='available':continue
  if (r['x'],r['y']) not in [('bc','tv'),('bcRest','complex'),('expected','actual')]:continue
  out.append([dict(tv='All species',complex='After removal',actual='Abundance reference')[r['y']]]+[r[k] for k in ('n','people','beta','lo','hi','partialR2','q')])
 assert sorted(x[1] for x in out)==[160,206,208]
 tab(a,['Comparison','Pairs','Patients','Slope','95% CI low','95% CI high','Partial R²','q'],out,'213 adjacent pairs in total. Eligible sets overlap. Removal excludes both endpoint dominants and requires at least two remaining contributors per endpoint. See S40_Retained_species.')
 assert set(Y)==set(D) and nuniq(D['S20_Paired_detection'],'patient')==102
 return Y
if __name__=='__main__':
 y=public()
 for k,o in y.items(): print(k,len(o['values'])-1)
 P('summaries2.json').write_text(json.dumps(y,ensure_ascii=False,allow_nan=False))
