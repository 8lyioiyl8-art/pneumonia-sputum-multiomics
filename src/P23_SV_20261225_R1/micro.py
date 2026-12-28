exec(open('common.py').read())
f=P.parent/'P4/02_RawData/_metadata/P4_Laboratory_20261114_R1.csv'
orig=P/'05_Audit_Code/code/P23_F25_20261221_labs01.py'
script=orig.read_text(encoding='utf-8-sig').splitlines()
print('input4',sha(f),sha(orig))
q=pd.read_csv(f,dtype=str,keep_default_na=False)
q=q[q.admission_id.isin(A.adm)]
print('P4',len(q),list(q)[:20])
q=q[q.specimen_collection_time.str.match(r'^\d{4}-\d\d-\d\d')].copy()
records=[]
for x in q.to_dict('records'):
 key=x['laboratory_test_name'];v0=x['laboratory_result_verbatim'].strip();ty=x['specimen_type'];panel=x['laboratory_panel_verbatim_zh']
 if ty not in ['sputum','nasopharyngeal swab','bronchial lavage fluid','bronchoalveolar lavage fluid','throat swab']:continue
 if panel in ['呼吸道病原体核酸检测六项','（痰）下呼吸道病原菌核酸六项'] and v0 in ('阴性','阳性'):
  tag='PCR6';sp=key if v0=='阳性'else ''
 elif 'Routine culture and identification' in key:
  tag='culture_named';sp=key.split(' | ')[0]if ' | 'in key else ''
  if sp and re.search('susceptib|antibiotic|resist|beta.lact|[0-9]',sp,re.I):sp=''
 else:continue
 records.append([x['admission_id'],ty,tag,sp,x['specimen_collection_time'],x['laboratory_report_time']])
c=pd.DataFrame(records,columns='adm site mode name dt rpt'.split())
print('sp',c.query("site=='sputum' and mode=='culture_named'").name.value_counts().head(12).to_dict())
z=adm.set_index('admission_id')
fs=A.sort_values(['day','adm']).drop_duplicates('pat')
rr=[];cases=pd.DataFrame(index=z.index);cases['patient']=cases.index.map(A.set_index('adm').pat.to_dict()).map(pid);cases['stay']=cases.index.map(eid);cases['first']=cases.index.isin(fs.adm)
def stamp(y):return pd.to_datetime(y.str[:19],format='mixed',errors='coerce')
a0=stamp(z.admission_time);ab0=stamp(ab.start).groupby(ab.admission_id).min()
for k,g in c.groupby(['site','mode']):
 for label,ix in [('all',z.index),('first',fs.adm)]:
  y=g[g.adm.isin(ix)];w=y[y.name.ne('')]
  rr.append([*k,label,y.adm.nunique(),w.adm.nunique(),w.adm.map(z.patient_id).nunique()])
 for field in ('dt','rpt'):
  time0=stamp(g[field]).where(g.name.ne('')).groupby(g.adm).min()
  cases[k[0]+'_'+k[1]+'_'+field]=(time0-a0).dt.total_seconds()/3600
 cases[k[0]+'_'+k[1]]=np.select([cases.index.isin(g[g.name.ne('')].adm),cases.index.isin(g.adm)],['named_or_positive','no_named_positive'],'no_record')
cases['ABX_h']=(ab0-a0).dt.total_seconds()/3600
cases['first_report']=cases.filter(regex='_rpt$').min(axis=1)
cases['first_collect']=cases.filter(regex='_dt$').min(axis=1)
cases['sputum_report']=cases.filter(regex='^sputum.*_rpt$').min(axis=1)
cases['sputum_collect']=cases.filter(regex='^sputum.*_dt$').min(axis=1)
cases['sputum_signal']=cases.index.isin(c[(c.site=='sputum')&c.name.ne('')].adm)
cases['any_signal']=cases.index.isin(c[c.name.ne('')].adm)
save(cases,'D11_raw')
print(save(pd.DataFrame(rr,columns='site assay set measured signal people'.split()),'D12_micro').query("site=='sputum'"))
for tag,w in [('all',cases),('first',cases[cases['first']])]:
 print('clinical',tag,w.sputum_signal.sum(),w.any_signal.sum(),w.first_report.notna().sum(),w.first_report.between(0,48).sum(),w.sputum_report.between(0,48).sum(),(w.first_report<w.ABX_h).sum(),w.first_collect.between(0,48).sum(),w.first_report.lt(0).sum())
print('blankprobe',[(k,type(L[k]).__name__)for k in ['HD','H','cl']])
for n in ['CLINICAL_WBC','CLINICAL_ALB','CLINICAL_hsCRP']:
 print(n,len(L['H'][n]),type(L['H'][n]),type(next(iter(L['H'][n].values()))))
