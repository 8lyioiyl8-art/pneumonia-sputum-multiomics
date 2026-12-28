exec(open('common.py').read())
q=table('P23_Q_values.tsv')
m=table(J/'out_C03loo.tsv.gz')
m=m[(m.set=='all')&m.rep&(m.qrep<.05)]
assert len(m)==28
rr=[]
for _,r in q[q.iloc[:,0]=='2b'].iterrows():
 t=m[(m.id==r.iloc[2])&(m.contrast.astype(str)==str(r.iloc[3]))]
 assert len(t)==1
 w=t.iloc[0];v1=[w.ratio_beta,w.ratio_lower,w.ratio_upper];truth=r.iloc[5:8].to_numpy().astype(float)
 rr.append([r.iloc[2],r.iloc[3],w['fit'],w.qrep,*v1,*truth,np.allclose(v1,truth)])
print('FIG2',len(rr),sum(k[-1]for k in rr))
save(pd.DataFrame(rr,columns='peak contrast fit qrep ratio lo hi shown shownLo shownHi agree'.split()),'E15_fig2')
save(m,'E17_C03')
q=l[l.row.isin(adj.index)].copy();q['adm']=q.row.map(d.adm);q=q[q.duplicated(['adm','f'],keep=False)]
u=adj.copy();u[['tv','lead','frac']]=q.groupby('row')[['tv','lead','frac']].mean().reindex(u.index)
print('frac',adj.frac.describe().tolist(),adj.shareCt.describe().tolist())
rr=[]
for fam,dt,cov,extra in [('pooled',adj,tech,'hx rx new unc'),('each',dd,'day age sex seq','hx prior nnew nunc'),('shared',diff(u),'day age sex seq','hx prior nnew nunc')]:
 data=dt.dropna(subset=('tv bc fc POS NEG frac rich intensity miss '+cov+' '+extra).split())
 for y in ['POS','NEG']:
  for tag,t in [('both',''),('frac','frac'),('med',extra),('medfrac',extra+' frac'),('count','shareCt'),('medcount',extra+' shareCt'),('allcount',extra+' shareCt rich miss intensity'),('all',extra+' frac rich miss intensity')]:
   rr.append(model(data,'tv',y,(cov+' bc fc '+t).strip(),fam,tag,'fixed',True))
  for tag,t in [('noBC',''),('BC','bc'),('BCFC','bc fc')]:
   rr.append(model(dt.dropna(subset=['switch','bc','fc',y]),'switch',y,(cov+' '+t).strip(),fam+'_rank',tag,'fixed',True))
p0=reg(rr,'C12_nested')
print(p0.query("family=='pooled'")[['test','n','y','beta','lo','hi','q']].to_string(index=False))
print('target',table('res/E13_final6f.tsv').groupby('位置').agg({'people':['min','max'],'same_sample':['min','max'],'all_observed':['min','max']}).to_string())
print('fcounts',table('res/E14_fig1.tsv').agree.sum())
print('R16',[(x.name,sha(x))for x in Path().glob('*docx')])
print('r4',table('res/E04_paths.tsv').agree.sum())
print('Epg',list(table('res/E08_sheets.tsv').query('sheet.str.startswith("S42")',engine="python").sheet))
print('over',table('res/D18_protein.tsv').query("q<.05 and realQ<.05").groupby('peak').size().to_dict())
print('k0',table('res/D19_matched.tsv').query("cov=='age sex day0 batch2' and source=='legacy'").beta.to_list())
