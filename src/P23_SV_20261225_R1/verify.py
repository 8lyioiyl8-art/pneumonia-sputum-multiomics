exec(open('common.py').read())
m=table(B/'out_C03.tsv.gz')
print('C03',m[m.id=='MP4476'][['id','batch','contrast','observed','ratio','lower','upper']].head(10).to_string(index=False))
q=table("P23_Q_values.tsv")
rr=[]
for h0 in [0,1]:
 h1=table(D/'P23_103_20261224_R1'/('src_1b'+str(h0)+'.tsv'))
 for j,g in h1.groupby('round'):
  u=q[(q.iloc[:,1]=='src_1b'+str(h0))&(q.iloc[:,2]==j)].iloc[0]
  rr.append([u.iloc[1],j,len(g),g.H.median(),float(u.iloc[5]),len(g)==int(u.iloc[4]) and np.isclose(g.H.median(),float(u.iloc[5]))])
save(pd.DataFrame(rr,columns='src rnd n median figure agree'.split()),'E14_fig1')
rr=[]
for _,r in q[q.iloc[:,0]=='2b'].iterrows():
 t=m[(m.id==r.iloc[2])&(m.contrast.astype(str)==str(r.iloc[3]))]
 for i,w in t.iterrows():
  v1=[w.ratio,10**w.lower,10**w.upper];truth=r.iloc[5:8].to_numpy().astype(float)
  if np.allclose(v1,truth):rr.append([r.iloc[2],r.iloc[3],w.batch,w.observed,*v1,*truth])
print('FIG',len(rr));save(pd.DataFrame(rr,columns='peak contrast batch observed ratio lo hi shown shownLo shownHi'.split()),'E15_fig2')
print('ids',q[q.iloc[:,0]=='2b'].iloc[:,2].nunique())
print('C03tab',m.groupby(['batch','observed']).agg({'qrep':['size','count']}).to_string())
print('05',list(table('res/C04_deltas.tsv'))[:10])
z=table('res/C08_roles.tsv')
z=z.rename(columns={'firstQ':'firstQ_legacy'})
q=np.load(J/'E04_first_final.npz')
x=pd.DataFrame(q['q'],index=q['names'],columns=q['y'])
z['firstQ_final']=[x.at[f,k] if f in x.index else np.nan for f,k in zip(z.f,z.id)]
save(z,'C11_roles')
s=table('res/E12_scope.tsv')
w=table(J/'out_overlap.tsv.gz')
d1=[]
for r in s.itertuples():
 g=w[(w.layer==r.layer)&(((w.s1==r.left)&(w.s2==r.right))|((w.s1==r.right)&(w.s2==r.left)))]
 d1.append([r.layer,r.left,r.right,len(g),g[['beta1','beta2']].notna().all(axis=1).sum(),g.both.eq(2).sum(),r.R16,r.R16_estim,r.R16_pass])
print(save(pd.DataFrame(d1,columns='layer first second full estimable retained S42e estim pass'.split()),'E16_S42e').to_string(index=False))
print("clip",table('res/A10_roundtrip.tsv').groupby('patient').size().to_dict())
print("d1",list(d))
out0=table(E/'out_clinical_coverage.tsv.gz')
save(out0,'D24_coverage')
print('M8',out0.people.max())
print("dft",table('res/C01_models.tsv').query("family=='delta_shared' and feature=='common' and x=='tv' and y=='POS'")[['test','beta','lo','hi','min_loo','max_loo','wildP']].round(4).to_string(index=False))
