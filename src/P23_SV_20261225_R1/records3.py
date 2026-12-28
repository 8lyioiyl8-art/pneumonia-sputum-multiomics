exec(open('common.py').read())
def localtime(v0,**kw):
 print('zone',v0.name,v0.astype(str).str.extract(r'([+-]\d\d:\d\d)$')[0].value_counts().head(2).to_dict())
 return pd.to_datetime(v0.astype(str).str.slice(0,19),**kw)
def csv7(n):return pd.read_csv(P/f'02_RawData/_metadata/P23_{n}_20261114_R1.csv',dtype=str,keep_default_na=False)
ad=csv7('admissions');diag=csv7('Diagnoses')
print('screen',ad.shape,ad.admission_id.nunique(),ad.patient_id.nunique())
print('ad',[k for k in ad if re.search('onset|dura|time|diagn|pathog|enro|criteria|sympt|inclu|eligib|admi|hist|test',k)])
print('diag',list(diag))
print('assay',part('clinical3',161,162))
exec(part('clinical3',161,168))
print('history',table(B/'history_per_admission_private.tsv').groupby(['state','group'],dropna=False).size().to_dict())
z=ad[ad.admission_id.isin(A.adm)].copy().set_index('admission_id')
assert len(z)==121 and set(z.index)==set(A.adm)
print('bind',(A.adm.map(z.patient_id)==A.pat).sum(),(pd.to_numeric(A.adm.map(z.age_years),errors='coerce')==A.age).sum())
t=pd.DataFrame(index=z.index)
t['patient']=t.index.map(A.set_index('adm').pat.to_dict()).map(pid)
t['episode']=t.index.map(eid);t['first']=t.index.isin(firstids);t['dx_rows']=diag.groupby('admission_id').size().reindex(t.index,fill_value=0)
t['history']=t.index.map(table(B/'history_per_admission_private.tsv').set_index('admission_id').state)
t['count']=t.index.map(h['main']['count'])
t['drug_records']=t.index.isin(er.admission_id)
t['ABX']=t.index.isin(ab.admission_id)
for lab,g in cult.groupby('assay'):
 t[lab]=t.index.isin(g.admission_id);t[lab+'Positive']=t.index.isin(g[g.pos].admission_id)
 t[lab+'SputumPos']=t.index.isin(g[g.pos&(g.specimen_type=='sputum')].admission_id)
 for k in ['specimen_collection_time','laboratory_report_time']:
  dt=localtime(g[k],errors='coerce',format='mixed');r=dt.groupby(g.admission_id).min()
  t[lab+k[:4]]=(r-localtime(z.admission_time,errors='coerce',format='mixed')).dt.total_seconds()/3600
  p=dt[g.pos].groupby(g.loc[g.pos,'admission_id']).min()
  t[lab+k[:4]+'Pos']=(p-localtime(z.admission_time,errors='coerce',format='mixed')).dt.total_seconds()/3600
t['pos']=t.culturePositive|t.PCRPositive
t['anytest']=t.culture|t.PCR
t['firstABX']=(localtime(ab.start,format='mixed',errors='coerce').groupby(ab.admission_id).min()-localtime(z.admission_time,format='mixed',errors='coerce')).dt.total_seconds()/3600
t['firstPosHours']=t[['culturelaboPos','PCRlaboPos']].min(axis=1)
t['firstSampleDay']=(localtime(A.day).groupby(A.adm).min()-localtime(z.admission_time,format='mixed',errors='coerce').dt.normalize()).dt.days
t['posByDay']=np.floor((t.firstPosHours+localtime(z.admission_time,format='mixed',errors='coerce').dt.hour)/24)<=t.firstSampleDay
t['beforeABX']=(t.firstPosHours<=t.firstABX)&t.firstABX.notna()
save(t,'D01_records')
print('pos',t.sum(numeric_only=True).iloc[-6:].to_dict())
rr=[]
for col in ['culture','PCR','culturePositive','PCRPositive','cultureSputumPos','PCRSputumPos','anytest','pos','ABX','drug_records','posByDay','beforeABX']:
 rr.append([col,t[col].sum(),t[t[col]].patient.nunique(),t[t['first']][col].sum()])
print(save(pd.DataFrame(rr,columns='test episodes people first'.split()),'D02_lab').to_string(index=False))
rr=[]
for name,w in [('all',ad),('included',ad[ad.admission_id.isin(A.adm)]),('outside',ad[~ad.admission_id.isin(A.adm)])]:
 for k in ['age_years','baseline_temperature','baseline_spo2','baseline_curb65_recorded','baseline_respiratory_rate']:
  p=pd.to_numeric(w[k],errors='coerce')
  rr.append([name,k,len(w),w.patient_id.nunique(),p.count(),*p.quantile([.25,.5,.75])])
save(pd.DataFrame(rr,columns='group field episodes people known Q1 median Q3'.split()),'D03_coverage')
print('history',t.groupby(['first','history'],dropna=False).size().to_dict())
print('dxnames',[x for x in diag if 'diagn' in x])
print('specimen',cult.groupby(['assay','specimen_type']).pt.nunique().to_dict())
print('posreport',t.firstPosHours.describe(),t.firstABX.describe())
