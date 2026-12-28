exec(open('common.py').read())
k0=pd.DataFrame(L['cov']).T.loc[U].recorded_batch
rr=[];rx=[]
for code0,name in [('WBC','White blood cell count'),('hsCRP','High-sensitivity C-reactive protein'),('ALB','Albumin (bromocresol green method)')]:
 yy=pd.Series(L['H']['CLINICAL_'+code0])
 ex=labs[next(r0 for r0 in labs if r0.startswith(name+'|')and r0.endswith('venous blood'))].dropna()
 print('matchlab',name,len(ex),len(yy),len(ex.index.intersection(yy.index)),(ex-yy).abs().max())
 for ver,y in [('legacy',yy),('expanded',ex),('shared',ex.reindex(yy.index))]:
  base=A.assign(y=y,x=SH.Shannon,batch2=(k0!='第一批次').astype(float)).dropna(subset=['x','y'])
  zz=first(base)
  for cv in ['age sex day0','age sex day0 batch2']:
   X=np.c_[np.ones(len(zz)),zz.x,zz[cv.split()]]
   rr.append([code0,ver,cv,len(zz),*fit(X,zz[['y']].values,zz.pat.values,hc=True)[0]])
  tmp=base.groupby('adm').filter(lambda x:len(x)>1)
  for adm0,t in tmp.groupby('adm'):
   for g0,g1 in [('R1','R2'),('R2','R3')]:
    a0=t[t.rnd==g0];a1=t[t.rnd==g1]
    if len(a0)*len(a1):rx.append([ver,code0,pid[t.pat.iloc[0]],eid[adm0],g0+g1,a1.x.iloc[0]-a0.x.iloc[0],a1.y.iloc[0]-a0.y.iloc[0]])
z=pd.DataFrame(rr,columns='lab source cov n beta se df lo hi p'.split())
z['q3']=z.groupby(['source','cov']).p.transform(bh)
print(save(z,'D19_matched').iloc[1::6].to_string(index=False))
print(save(pd.DataFrame(rx,columns='source lab patient stay gap deltaX deltaY'.split()),'D20_adjacent').groupby(['source','lab']).patient.agg(['size','nunique']))
print('S30',zipfile.ZipFile(D/'P23_103_20261224_R1'/'Support.zip').read('S30_three.tsv').decode('utf-8-sig')[:400])
ad=pd.DataFrame(meta['admissions']);ad=ad[ad.fixed_group=='原肺炎病例'].set_index('admission_id')
od=pd.read_csv(P/'02_RawData/_metadata/P23_Orders_20261114_R1.csv',dtype=str)
print('orders',od.admission_id.nunique(),list(od)[-12:],ad.index.isin(od.admission_id).sum())
print('B6',table('res/B06_detection.tsv').iloc[:,3:].sum())
print('first',pd.read_csv('res/E09_combinations.tsv',sep='\t').to_string(index=False))
print('raw',list(aa)[:10] if 'aa'in globals()else '')
print('old',zipfile.ZipFile(D/'P23_R82_deepen01.zip').namelist()[:12])
print('nfig',len(table('P23_Q_values.tsv')))
print('batchwarning',pd.crosstab(k0,A.rnd))
print('coverage',table(E/'out_clinical_coverage.tsv.gz').head(2).to_string(index=False)[:310])
