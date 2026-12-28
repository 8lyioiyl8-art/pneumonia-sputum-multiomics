exec(open('common.py').read())
tri=A.reset_index().pivot(index='adm',columns='rnd',values='i').dropna()
st=tri.apply(lambda x:x.map(rank))
state=np.select([st.nunique(axis=1)==1,st.R1==st.R3,st.R2==st.R3,st.R1==st.R2],['same','return','early','late'],'all')
gm=S0.max(axis=1)-np.partition(S0.values,-2,axis=1)[:,-2]
r0=tri.apply(lambda x:x.map(gm))
q=l[l.row.isin(adj.index)].copy();q['adm']=q.row.map(d.adm)
q=q[q.duplicated(['adm','f'],keep=False)]
u=adj.copy();u[['tv','lead']]=q.groupby('row')[['tv','lead']].mean().reindex(u.index)
t=u[u.state.isin(['early','late'])].pivot(index='adm',columns='switch',values='lead').dropna()
out=st.apply(lambda x:x.map(N));out['group']=state;out['margin_min']=r0.min(axis=1);out['first']=out.index.isin(firstids);out['patient']=out.index.map(A.drop_duplicates('adm').set_index('adm').pat).map(pid);out['episode']=out.index.map(eid);out['self_control']=out.index.isin(t.index)
out['lead0']=t[0];out['lead1']=t[1]
save(out,'A01_triplets')
rr=[]
for tag,k in [('full',out),('clear',out[out.margin_min>.05]),('first',out[out['first']]),('equal',out)]:
 for group,o in k.groupby('group'):
  rr.append([tag,group,len(o),o.patient.nunique(),len(k),k.patient.nunique(),(1/k.groupby('patient').size().loc[o.patient]).sum()/k.patient.nunique() if tag=='equal' else len(o)/len(k),o.self_control.sum()])
save(pd.DataFrame(rr,columns='rule group stays people total patients fraction self'.split()),'A02_patterns')
print('23',len(t),t.mean().values,ci((t[1]-t[0]).values,out.loc[t.index,'patient'].values),sum(gm==0))
mag=pd.read_pickle(B/'matches.pkl')
mg=mag[mag.passQC==True].groupby(['i','function','species']).family.nunique().to_dict()
m=l.merge(d[['pat','adm','gap','i','j','switch','first']],left_on='row',right_index=True)
b=m[m.gap!='13'].copy()
n=b[b.fold.le(np.log2(1.25))].copy()
rr=[]
for nm,g in [('total',b),('near',n),('strict',n[n.fold<=np.log2(1.1)])]:
 for (lead,big),z in g.groupby([g.lead.fillna(-1),g.tv>=.5]):
  rr.append([nm,lead,big,len(z),z.pat.nunique(),z.adm.nunique(),z.f.nunique(),z.tv.mean()])
save(pd.DataFrame(rr,columns='scope lead_change TV_ge_half events patients admissions pathways meanTV'.split()),'A03_cross')
t=n[n.lead==1].copy()
for key,i,j in [('A','i','j'),('B','j','i')]:
 def ext(f,k):
  vv,_,top,s,w=ss[f,k];ar=sorted(vv,key=vv.get,reverse=True)
  return ar[0],top,top-(vv[ar[1]] if len(ar)>1 else 0),s/w,F.at[k,f],mg.get((k,f,ar[0]),0)
 t[[key+c for c in ['','share','gap','coverage','total','genes']]]= [ext(f,k)for f,k in zip(t.f,t[i])]
 t[key+'other']=[ss[f,k][0].get(c,0)for f,k,c in zip(t.f,t[j],t[key])]
t['ratio']=t.Btotal/t.Atotal;t['strict']=t.fold<=np.log2(1.1);t['clear']=(t.Agap>.05)&(t.Bgap>.05);t['mag']=(t.Agenes>0)&(t.Bgenes>0);t['covered']=t.cover>=.5
t['joint']=t.strict&t.clear&t.covered;t['all4']=t.joint&t.mag
t['patient']=t.pat.map(pid);t['episode']=t.adm.map(eid)
t['focus']=t.A.isin([AA,CC])&t.B.isin([AA,CC])
fs=['PWY-7953','SER-GLYSYN-PWY','PWY-7229','TRPSYN-PWY','THRESYN-PWY']
t['five']=t.focus&t.f.isin(fs)
t['person_old']=pd.factorize(t.pat)[0]+1;t['stay_old']=pd.factorize(t.adm)[0]+1
t['reverse_here']=t.set_index(['adm','f','B','A']).index.isin(t.set_index(['adm','f','A','B']).index)
save(t.drop(columns='adm pat i j row'.split()),'A04_events')
t.to_pickle('events_private.pkl')
def summ(g):
 a1=g.set_index(['f','A','B']);y=a1.groupby(level=[0,1,2]).pat.nunique()
 def rev(cols):
  ix=g.set_index(cols+['A','B']).index
  return g[ix.isin(g.set_index(cols+['B','A']).index)]
 k=rev(['f']);h0=rev(['pat','f']);r=rev(['adm','f'])
 return [len(g),g.pat.nunique(),g.adm.nunique(),g.f.nunique(),len(y),sum(y>=2),k.f.nunique(),h0.f.nunique(),h0.pat.nunique(),r.f.nunique(),r.pat.nunique(),r.adm.nunique(),len(r)//2]
hd0='events patients stays paths directions repeated bidir_paths sameperson_paths sameperson_people return_paths return_people return_stays returns'.split()
rr=[];loo=[]
for name,z in [('any',t),('focus',t[t.focus]),('five',t[t.five]),('other',t[~t.focus])]:
 for rule,y in [('base',z)]+[(k,z[z[k]==1])for k in ['first','strict','clear','covered','mag','joint','all4']]:
  rr.append([name,rule]+summ(y))
 for k in z.pat.unique():loo.append([name,pid[k],sum(z.pat==k)]+summ(z[z.pat!=k]))
print(save(pd.DataFrame(rr,columns=['scope','rule']+hd0),'A05_summary').iloc[::4].to_string(index=False))
save(pd.DataFrame(loo,columns=['scope','excluded','lost']+hd0),'A06_loo')
rr=[]
for f0,g in t[t.focus].groupby('f'):
 y=n[n.f==f0]
 rr.append([f0,len(y),y.pat.nunique(),g[g.A==AA].pat.nunique(),g[g.A==CC].pat.nunique(),g.all4.sum(),g.joint.sum(),g.mag.sum()]+summ(g))
save(pd.DataFrame(rr,columns='path pairs eligible AB BA all4 strict3 MAG'.split()+hd0),'A07_path')
save(t.groupby(['f','A','B']).agg(events=('pat','size'),patients=('pat','nunique'),stays=('adm','nunique'),strict3=('joint','sum'),all4=('all4','sum')).reset_index(),'A08_directions')
