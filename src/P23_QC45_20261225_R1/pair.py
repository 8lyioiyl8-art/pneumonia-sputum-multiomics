exec(open('core.py').read())
w=openpyxl.load_workbook(files[2],read_only=True,data_only=True)
s0=pd.DataFrame(list(w.active.values)[1:],columns=['inj','name','group','order','batch'])
s=s0[s0.name.isin(nm.columns)].set_index('name')
print('map',len(s),s.index.nunique(),len(set(nm.columns)-set(s.index)),len(set(cl)-set(ids.name)),s0.loc[~s0.name.isin(nm.columns),'group'].tolist())
b=rd(B/'POSM01.tsv').set_index('name')
bn=rd(B/'NEGM01.tsv').set_index('name')
print('check',len(b),len(bn),set(b.index)==set(cl),b.batch.value_counts().to_dict(),(b.batch==bn.batch.reindex(b.index)).all())
assert len(set(cl))==343 and set(cl)==set(b.index) and b.batch.equals(bn.batch.reindex(b.index))
if len(s)==373:
 print('info',s.loc[b.index].batch.eq(b.batch).sum(),s.loc[b.index].order.eq(b.order).sum(),s.loc[qc].batch.value_counts())
print('nested',ids.groupby('adm').batch.nunique().value_counts().to_dict(),ids.groupby('pat').batch.nunique().value_counts().to_dict())
qs=[k for k in qc if 'ASSAY_A' in k];qt=[k for k in qc if 'ASSAY_B' in k]
assert len(qs)==14 and len(qt)==16
g={'QC':[qs,qt],'all343':[b.index[b.batch==i].to_list()for i in (1,2)],'P23':[ids.name[ids.batch==i].to_list()for i in (1,2)]}
i0=ids.drop_duplicates('pat')
g['one_person']=[i0.name[i0.batch==i].to_list()for i in (1,2)]
for r in ['R1','R2','R3']:
 tab=ids.loc[ids.rnd.eq(r)].drop_duplicates('pat')
 g[r]=[tab.name[tab.batch==i].to_list()for i in (1,2)]
corr=[];index=[]
for md in ('POS','NEG'):
 mtx=[pd.read_pickle(md+st+'.pkl') for st in ['pre','post']]
 for name,(g1,g2) in g.items():
  stats0=[]
  for tag,u,y in [('batch1',g1,g1),('batch2',g2,g2),('cross',g1,g2)]:
   cells=np.triu_indices(len(u),1) if tag!='cross' else np.s_[:,:]
   p,q=[z.loc[u,y].to_numpy()[cells].flatten() for z in mtx]
   val=[md,name,tag,len(u),len(y),len(p),*np.quantile(p,[.25,.5,.75]),*np.quantile(q,[.25,.5,.75]),np.median(q-p),sum(q>p),sum(q<p),p.min(),q.min()]
   corr.append(val);stats0.append([np.median(p),np.median(q)])
  gap=(np.array(stats0[0])+np.array(stats0[1]))/2-np.array(stats0[2])
  index.append([md,name,len(g1),len(g2),gap[0],gap[1],gap[1]-gap[0]])
out(pd.DataFrame(corr,columns='mode sample_set pairing n1 n2 pairs pre25 pre50 pre75 post25 post50 post75 median_paired_delta increased decreased premin postmin'.split()),'pairs')
out(pd.DataFrame(index,columns='mode sample_set n1 n2 gap_pre gap_post change'.split()),'gaps')
print(pd.DataFrame(index).round(5).to_string(index=False))
print('QC stats',pd.DataFrame(corr).query('1==1') if False else np.round([row[5:15]for row in corr if row[1]=='QC'],6))
print('raw files',[(k.name,k.stat().st_size) for k in D.rglob('*') if k.is_file()][:40])
print('date',ids.groupby(['batch','rnd'])['order'].agg(['size','min','median','max']).to_string())
