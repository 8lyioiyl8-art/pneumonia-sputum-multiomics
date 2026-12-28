exec(open('core.py').read())
u=pd.DataFrame(np.load('early.npy'),index=nm.index,columns=nm.columns).loc[m.index]
ix=ids.name
h=rd(svdir/'res/E17_C03.tsv')
ev=rd(svdir/'res/E13_final6f.tsv')
pics=[p.stem for p in Path('input').glob('特征*/*.png')]
groups={'example':pics,'fig2':h.id,'fig6f':ev['代谢峰'],'drug':rd(J/'out_groupHitsH05.tsv.gz').id,'history':rd(J/'out_groupHitsH03.tsv.gz').id,'H12':rd(svdir/'res/D18_protein.tsv').peak,'other':['MP1284','MP3461','MN10908','MN9894','MP8544','MP11509','MN12688','MP7226']}
Q1=[k for k in qc if 'ASSAY_A' in k];Q2=[k for k in qc if 'ASSAY_B' in k]
t=m[['Name','mode','RT [min]','m/z','qc','core','ok','rep']].copy()
for k,tr in groups.items():
 t[k]=t.index.isin(tr)
 print('selected',k,t[k].sum(),'shown',t.index[t[k]&t.example].tolist())
t['focus']=t[list(groups)].any(axis=1)
t['qc_n']=u[qc].gt(0).sum(1)
t['QCcomplete']=t.qc_n==30
t['QCpre']=u[qc].std(1).div(u[qc].mean(1)).where(t.QCcomplete)
t['QCratio_pre']=(u[Q2].mean(1)/u[Q1].mean(1)).where(t.QCcomplete)
t['QCratio_post']=nm[Q2].mean(1)/nm[Q1].mean(1)
def mat(x):
 return np.corrcoef(x.T)
for label,qi in [('1',Q1),('2',Q2)]:
 t['QCpost_'+label]=nm[qi].std(1)/nm[qi].mean(1)
 t['QCpre_'+label]=(u[qi].std(1)/u[qi].mean(1)).where(u[qi].gt(0).all(axis=1))
 ii=ids[ids.batch.eq(int(label))].index
 t['rate_'+label]=ob.loc[ii].mean()
 t['median_'+label]=v.loc[ii].median()
 t['orderQC_'+label]=nm[qi].rank(axis=1).corrwith(pd.Series(range(len(qi)),index=qi),axis=1)
t['paired_n']=u[ix].gt(0).sum(1)
t['QCimproved']=t.QCpre.gt(t.qc).where(t.QCcomplete)
t.index.name='ID'
out(t.reset_index(),'peaks')
out(t[t.focus].reset_index(),'key')
print(t.loc[t.example|t.fig2|t.other,['qc_n','QCpre','qc','QCratio_pre','QCratio_post','rep']].round(4).to_string())
z=[]
for tag,y0 in [('all',t),('rep',t[t.rep]),('focus',t[t.focus])]+[(k,t[t[k]])for k in groups]:
 for md,y in [('both',y0),('POS',y0[y0['mode']=='POS']),('NEG',y0[y0['mode']=='NEG'])]:
  w=y[y.QCcomplete]
  if len(y)==0: continue
  z.append([tag,md,len(y),y.rep.sum(),(y.qc<.3).sum(),len(w),(w.QCpre<.30).sum(),(w.qc<.30).sum(),(w.QCpre>w.qc).sum(),w.QCpre.median(),w.qc.median(),(w.QCratio_pre.between(.90,1.10)).sum(),(w.QCratio_post.between(.90,1.10)).sum(),y.QCratio_post.min(),y.QCratio_post.max(),y.qc.max()])
out(pd.DataFrame(z,columns='set mode univ rep passQC complete passPreComplete passPostComplete improved median_pre median_post near_before near_after minratio maxratio maxCV'.split()),'sets')
rr=[]
for r in h.itertuples():
 key=r.id
 k,l='R'+str(r.contrast)[0],'R'+str(r.contrast)[1]
 for batch in [1,2,0]:
  sel=ids if batch==0 else ids[ids.batch==batch]
  tab=sel.pivot(index='adm',columns='rnd',values='name')[[k,l]].dropna()
  uv=u.loc[key];pf=nm.loc[key]
  i,j=tab[k],tab[l]
  mask=(uv[i].values>0)&(uv[j].values>0)
  pre=np.log10(uv[j].values[mask]/uv[i].values[mask])
  post=np.log10(pf[j].values[mask]/pf[i].values[mask])
  rr.append([key,r.contrast,batch,r.beta,r.qrep,len(tab),len(pre),np.mean(pre),np.mean(post),np.median(pre),np.median(post),np.mean(np.sign(pre)==np.sign(post)),np.mean(np.log10(pf[j].values/pf[i].values))])
df=pd.DataFrame(rr,columns='ID contrast batch model_beta model_q eligible observed mean_pre mean_post med_pre med_post sign_keep mean_all_post'.split())
out(df,'paired')
for k,z in df.groupby('batch'):
 print('paired',k,len(z),z.observed.min(),(z.mean_pre*z.mean_post<0).sum(),(z.mean_post*z.model_beta<0).sum(),(z.mean_all_post*z.model_beta<0).sum())
print('map',ev['代谢峰'].unique().tolist()[:22])
print('models',rd(J/'out_C03adjust.tsv.gz').model.unique())
