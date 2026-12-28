from rebuild import *
# Use quantitative matrix entries, not old distance, ranking, share, comparison, or regression objects.
path_names=set(freeze('base.pkl')[1].columns)
matrix=SHARED/'PHASE_THREE_PROJECT_ANALYSIS_20261202_R1/HUMANN_NATIVE_ZERO_REJOIN_20261203_R1/results/70000001/MG_PATHWAYS/matrix.tsv'
native={}
it=csv.reader(read(matrix,'native_community_function_quantitation').decode('utf-8-sig').splitlines(),delimiter='\t')
header=next(it); indexes={k:n for n,k in enumerate(header) if k in U}
for row in it:
    key=row[0].split(':')[0]
    if key in path_names and '|' not in row[0]:
        native[key]={i:float(row[k]) for i,k in indexes.items() if row[k] not in ('NA','NaN','nan','NA_real_','None','')}
assert native.keys()==path_names
F=pd.DataFrame(native).reindex(U).dropna()
attest['pathways_fixed_by_label_only']=len(path_names)
attest['complete_functions']=dimensions('community',F.index)
raw=freeze('strata.pkl') # quantitative keyed HUMAnN strata before attribution, includes unclassified/total
profiles=defaultdict(dict)
for (f,i),record in raw.items():
    if f not in path_names or i not in F.index or not record.get('total',0)>0: continue
    q={k.rsplit('.s__',1)[-1].replace('_',' '):x for k,x in record.items() if x>0 and '.s__' in k}
    if not q: continue
    scale=sum(q.values()); order=sorted(q,key=q.get,reverse=True)
    diff=q[order[0]]-(q[order[1]] if len(order)>1 else 0)
    leader=order[0] if diff>0 else None
    profiles[i][f]=({k:x/scale for k,x in q.items()},leader,diff/scale,scale/record['total'])
print('rebuilt contribution shares',flush=True)
ATT={'Acinetobacter baumannii','Corynebacterium striatum'}
def paths(i,j):
    return profiles[i].keys() & profiles[j].keys()
def contributions(i,j):
    results={}
    for f in paths(i,j):
        x,a,g1,c1=profiles[i][f]
        y,b,g2,c2=profiles[j][f]
        z=0.5*sum(abs(x.get(k,0)-y.get(k,0)) for k in (x.keys()|y.keys()))
        lead=int(a!=b) if (a is not None and b is not None) else np.nan
        ratio=F.at[j,f]/F.at[i,f] if min(F.at[i,f],F.at[j,f])>0 else np.nan
        results[f]=dict(f=f,lead=lead,ratio=ratio,tv=z,near=.80<=ratio<=1.25,strict=1/1.10<=ratio<=1.10 and min(g1,g2)>.05 and min(c1,c2)>=.5,a=a,b=b,pair={a,b}==ATT)
    return results
adj={}; events=[]; pair_rows=[]; selfcases=[]
for stay,s in stays.items():
    for gap in ('12','23','13'):
        if 'R'+gap[0] not in s or 'R'+gap[1] not in s:continue
        i,j=s['R'+gap[0]],s['R'+gap[1]]
        if i not in F.index or j not in F.index:continue
        pair_rows.append(dict(person=A.at[i,'who'],stay=stay,gap=gap))
        if gap=='13':continue
        adj[i,j]=contributions(i,j)
        events.extend(dict(person=A.at[i,'who'],stay=stay,gap=gap,secondbatch=A.at[i,'b2']*A.at[j,'b2'],**ev) for ev in adj[i,j].values())
    if len(s)==3:
        x,y,z=[s['R'+k] for k in '123']
        if (top[x]==top[y])==(top[y]==top[z]): continue
        ux=adj.get((x,y),{}); uy=adj.get((y,z),{})
        common=ux.keys()&uy.keys()
        if not common: continue
        ab=[np.nanmean([m[k]['lead'] for k in common]) for m in (ux,uy)]
        if top[x]!=top[y]:ab.reverse()
        if np.isfinite(ab).all():selfcases.append(dict(person=A.at[x,'who'],same=ab[0],changed=ab[1]))
T=pd.DataFrame(events)
near=T[T.near]; changes=near[near.lead==1]
def count(a):
    return dict(n=len(a),patients=a.person.nunique(),stays=a.stay.nunique())
R=pd.DataFrame(pair_rows)
sets=[dict(scope='functional_pairs_'+k,**count(v)) for k,v in R.groupby('gap')]
sets.append(dict(scope='functional_pairs_adjacent',**count(R[R.gap!='13'])))
for name,y in [('all',T),('near',near),('switch',changes)]:
    sets.append(dict(scope=name,**count(y),pathways=y.f.nunique(),unique_leader=y.lead.count(),same=(y.lead==0).sum(),switch=(y.lead==1).sum(),switch_big=((y.lead==1)&(y.tv>=.5)).sum(),switch_small=((y.lead==1)&(y.tv<.5)).sum(),same_big=((y.lead==0)&(y.tv>=.5)).sum(),same_small=((y.lead==0)&(y.tv<.5)).sum()))
save(sets,'fig4_counts')
turn=[]
for name,g in [('all',changes),('specified',changes[changes.pair]),('other_pairs',changes[~changes.pair])]:
    for lab,y in [('primary',g),('strict3',g[g.strict])]:
        reverse=defaultdict(lambda:[set(),set()])
        for e in y.itertuples():
            p,q=sorted((e.a,e.b))
            reverse[e.f,p,q][int(p==e.a)].add(e.person)
        bidir=set(); diff=set();rep=set()
        for (f,_,_), (fore,back) in reverse.items():
            if fore and back:
                bidir.add(f)
                if len(fore|back)>1:diff.add(f)
                if min(len(fore),len(back))>=2:rep.add(f)
        r=y[y.gap=='12'].merge(y[y.gap=='23'],on=['person','stay','f'],validate='one_to_one')
        r=r[(r.a_x==r.b_y)&(r.b_x==r.a_y)]
        turn.append(dict(scope=name,rule=lab,**count(y),paths=y.f.nunique(),bidirectional=len(bidir),opposing_different_patients=len(diff),both_repeat=len(rep),returns=len(r),return_patients=r.person.nunique(),return_stays=r.stay.nunique(),return_paths=r.f.nunique(),max_returns_per_patient=r.groupby('person').size().max(),second_batch_returns=(r.secondbatch_x*r.secondbatch_y).sum(),second_batch_events=y.secondbatch.sum()))
save(turn,'fig4_reversal')
sc=pd.DataFrame(selfcases)
save([dict(n=len(sc),patients=sc.person.nunique(),unchanged=sc.same.mean(),switched=sc.changed.mean(),paired_difference=(sc.changed-sc.same).mean(),higher=(sc.changed>sc.same).sum())],'fig4_self')
print('reconstructed patterns and rank/TV',flush=True)
if __name__=="__main__":done()
