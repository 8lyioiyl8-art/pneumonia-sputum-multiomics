exec(open('common.py').read())
def raw0(n):return pd.read_csv(P/f'02_RawData/_metadata/P23_{n}_20261114_R1.csv',dtype=str,keep_default_na=False)
ad=raw0('admissions').set_index('admission_id')
sel=pd.DataFrame(meta['admissions']);sel=sel[sel.fixed_group=='原肺炎病例'].set_index('admission_id')
g=ad.loc[sel.index].copy()
g['group']=np.select([sel.membership_reason.str.contains('痰双组学至少两轮'),sel.membership_reason.str.contains('痰双组学至少一轮')],['in','one'],'none')
assert set(g[g.group=='in'].index)==set(A.adm)
g['male']=g.sex.eq('male').where(g.sex.isin(['male','female']))
print('sex',g.sex.value_counts().to_dict())
dx=raw0('Diagnoses');cm0=raw0('Comorbidities')
g['pneumonia']=g.index.isin(dx.loc[dx.diagnosis_verbatim_zh.str.contains("肺炎"),'admission_id'])
g['infection']=g.index.isin(dx.loc[dx.diagnosis_verbatim_zh.str.contains("肺炎|肺部感染|肺感染"),'admission_id'])
g['histEntries']=g.index.isin(cm0.admission_id)
g['chiefTime']=g.chief_complaint_verbatim_zh.str.contains(r'[零一二三四五六七八九十两半\d]+[余多来]?(小时|天|日|周|月|年)')
g['shortMention']=g.chief_complaint_verbatim_zh.str.contains(r'(?<![\d十])(?:1|2|一|两|二|半)[天日]|小时')
ep=P.parent/'P4/03_Results/Tables/P405_R2_final_executed_record_original_literal_source_adapter_20261206_R1.tsv'
e0=table(ep);e0=e0[e0.admission_id.isin(g.index)]
g['drugRecord']=g.index.isin(e0.admission_id)
g['ABX']=pd.Series(g.index.isin(e0.loc[e0.original_systemic_antibacterial_JSON.astype(str).str.lower()=="true",'admission_id']),index=g.index).where(g.drugRecord)
print('ords',list(raw0('Orders'))[:28])
print('meta keys',list(meta['samples'][0]['raw_fields'])[:35])
print('matches',g.groupby('group').patient_id.nunique().to_dict())
rr=[]
for k in ['age_years','male','baseline_temperature','baseline_spo2','baseline_curb65_recorded','baseline_respiratory_rate','length_of_stay_recorded','histEntries','ABX','drugRecord','infection','pneumonia','chiefTime','shortMention']:
 for label,w in g.groupby('group'):
  y=pd.to_numeric(w[k],errors='coerce').astype(float)
  rr.append([label,len(w),w.patient_id.nunique(),k,y.count(),y.mean(),y.std(),*y.quantile([.25,.5,.75]),y.sum() if len(set(y.dropna())-{0,1})==0 else np.nan])
save(pd.DataFrame(rr,columns='group stays people variable valid mean sd q25 median q75 positives'.split()),'D04_screen')
r=table(dest/'D01_records.tsv').set_index('episode')
for k in ['pneumonia','infection','chiefTime','shortMention','histEntries']:r[k]=g[k].rename(index=eid).reindex(r.index)
save(r.reset_index(),'D05_cases')
print('cases',r[['pneumonia','infection','chiefTime','shortMention','histEntries']].sum().to_dict())
print('hist',r[r['first']].groupby('history').size().to_dict())
print('time',r.firstPosHours.between(0,48).sum(),r.firstPosHours.lt(0).sum(),r.firstPosHours.gt(48).sum())
print('stage',dx.diagnosis_stage.value_counts().to_dict())
print('orderCoverage',g.groupby('group').drugRecord.sum().to_dict())
dd0=pd.DataFrame(meta['detections'])
dd0=dd0[(dd0.modality=='宏基因组')&(dd0.sample_type=='深咳痰')]
print('blank',dd0.blank_id.notna().sum(),dd0.blank_id.nunique(),dd0.sample_id.nunique(),len(dd0),dd0.detection_status.value_counts().to_dict())
dd0=dd0[dd0.sample_id.isin(A.s)]
print('dd0',len(dd0),dd0.sample_id.nunique(),dd0.detection_status.value_counts().to_dict())
print('ds',list(dd0.columns))
k0=pd.DataFrame(L['cov']).T.loc[U].recorded_batch
t=pd.read_pickle('events_private.pkl');t=t[t.focus]
spe=pd.read_pickle(B/'matches.pkl');spe=spe[spe.passQC==True]
rr=[]
for taxon in [AA,CC]+[x for x in tx if x.startswith(('Acinetobacter ','Corynebacterium ')) and x not in [AA,CC] and S[tx[x]].count()>=20]:
 k=tx[taxon];z=S[k];who=rank==k
 end=set(t.loc[t.A==taxon,'i'])|set(t.loc[t.B==taxon,'j'])
 for label,idx in list(A.groupby(k0).groups.items())+list(A.groupby('rnd').groups.items())+[('total',A.index)]:
  mz=z.loc[idx];sel=who.loc[idx]
  magset=set(spe[spe.species==taxon].i)
  rr.append([taxon,label,len(idx),mz.notna().sum(),(mz>0).sum(),(mz>0).mul(mz<.001).sum(),*mz.quantile([.05,.5,.95]),sel.sum(),len(set(idx)&end),len(set(idx)&magset),len(set(idx[sel])&magset)])
save(pd.DataFrame(rr,columns='species batch n available positive below_001 p05 median p95 rank1 focusEnds magFamily rank1mag'.split()),'D06_species')
print('seqcheck',A.s.map(dd0.drop_duplicates('sample_id').set_index('sample_id').batch).eq(k0).sum())
