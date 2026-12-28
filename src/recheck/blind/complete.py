from ecology import *
import io
# Formal norm quantities, frozen sample key and upstream-observation mask only.
met=pickle.loads(read(M/'unifiedM.pkl','MS_name_map_annotations_detection_mask'))
features=[]; logged=[]; detections=[]
for mode in ('POS','NEG'):
    names0,ann,observed=met[mode]
    ann=ann.copy()
    ff=Path(__import__('os').environ['P23_DATA_HOME'])/'inputs/assays/metabolomics/sputum/ASSAY91004/Report/results_origin/1_Quality_Control/1.3_DataPreprocess'/('meta.data_'+mode.lower()+'_norm.tsv')
    values=pd.read_csv(io.BytesIO(read(ff,mode+'_final_norm')),sep='\t',index_col='ID')
    assert values.index.equals(ann.index) and np.all(values.to_numpy()>0)
    roles=names0.dropna(subset=['i']).set_index('i').reindex(U)
    assert (roles.sample_id==pd.Series([L['by'][i]['sample_id'] for i in U],index=U)).all()
    if mode=='NEG':assert A.run.equals(roles.order.astype(float))
    A['run']=roles.order.astype(float)
    measures=pd.concat([o[1] for o in observed.values()],axis=1).loc[values.index,roles.name]
    ann['detect']=measures.mean(axis=1)
    detections.append(measures.T.set_axis(U))
    q=values[values.columns.difference(names0.name)]
    ann['rsd']=q.std(axis=1)/q.mean(axis=1)
    ann['mode']=mode
    features.append(ann)
    logged.append(np.log10(values[roles.name].T.set_axis(U)))
ann=pd.concat(features)
ann['idkey']=ann['InChI Key'].where(ann['InChI Key'].str.fullmatch('[A-Z]{14}-[A-Z]{10}-[A-Z]',na=False),pd.Series(ann.index,index=ann.index))
ann=ann[(ann.rsd<=.30)&(ann.detect>=.5)].sort_values(['detect','rsd','Total score'],ascending=[False,True,False],kind='stable').drop_duplicates('idkey')
Y=pd.concat(logged,axis=1)
Y={mo:Y[ix.index].to_numpy(float) for mo,ix in ann.groupby('mode')}
attest['feature_numbers']={k:v.shape[1] for k,v in Y.items()}
Z={mo:pd.DataFrame(stats.zscore(y,axis=0,ddof=1),index=U) for mo,y in Y.items()}
record=freeze("fxh2_private.pkl")[0]["main"]["count"]
meds=freeze("expos0.pkl")[1].drop(columns=['unknown'],errors='ignore')
def medications(x,y):
    a,b=meds.loc[x],meds.loc[y]
    return np.array([a.eq(1).sum(),(a.eq(0)&b.eq(1)).sum(),(a.isna()|(a.eq(0)&b.isna())).sum()],float)
quality={
    'richness':{u:len(spe[u]) for u in U},
    'missing':1-pd.concat(detections,axis=1).loc[:,ann.index].mean(axis=1),
    'intensity':pd.concat(logged,axis=1).loc[:,ann.index].median(axis=1)}
rows=[]
for stay,s in stays.items():
    if len(s)!=3:continue
    i,j,k=(s[r] for r in ('R1','R2','R3'))
    b=adj.get((i,j),{});c=adj.get((j,k),{})
    def diff(v): return v(j,k)-v(i,j)
    def fdist(x,y):
        if x not in F.index or y not in F.index:return np.nan
        t=F.loc[x].to_numpy();w=F.loc[y].to_numpy()
        return abs(t-w).sum()/(abs(t)+abs(w)).sum()
    r=dict(person=A.at[i,'who'],age=A.at[j,'age'],male=A.at[j,'male'],day=diff(lambda x,y:A.at[y,'day']-A.at[x,'day']),run=diff(lambda x,y:A.at[y,'run']-A.at[x,'run']),bc=diff(lambda x,y:comp(spe[x],spe[y])),fc=diff(fdist))
    shared=b.keys()&c.keys()
    r['tv_each']=np.mean([z['tv'] for z in c.values()])-np.mean([z['tv'] for z in b.values()]) if c and b else np.nan
    r['tv_shared']=np.mean([c[key]['tv']-b[key]['tv'] for key in sorted(shared)]) if shared else np.nan
    for mo,z in Z.items():
        r[mo]=diff(lambda x,y:np.sqrt(np.mean((z.loc[x].to_numpy()-z.loc[y].to_numpy())**2)))
    v1,v2=medications(i,j),medications(j,k)
    r.update(history=record.get(stay,np.nan),prior=v1[0],initiated=v1[1]+v2[1],unknown=v1[2]+v2[2])
    for name,vec in quality.items():
        r[name]=abs(vec[k]-vec[j])-abs(vec[j]-vec[i])
    rows.append(r)
frame=pd.DataFrame(rows)
print('distances reconstructed',flush=True)
def cr2(d,mode,test,extra=()):
    predictors=[test,'day','age','male','run',*extra]
    data=d.dropna(subset=[*predictors,mode,'person'])
    predictors=[p for p in predictors if data[p].nunique()>1]
    n=len(data)
    X=np.column_stack((np.ones(n),data[predictors].to_numpy(dtype=float)))
    y=data[mode].to_numpy(dtype=float)
    assert min(np.linalg.svd(X,compute_uv=False))>1e-9 and predictors[0]==test
    Q,R=np.linalg.qr(X)
    b=np.linalg.solve(R,Q.T@y)
    # I-H block inverse square roots; residual projector provides Satterthwaite moments.
    V=np.eye(n)-Q@Q.T
    line=np.linalg.solve(R,Q.T)[1,:]
    scores=[];basis=[];sse=np.zeros(2)
    which=data.person.to_numpy()
    nested=np.delete(X,1,axis=1)
    v0=y-nested@np.linalg.lstsq(nested,y,rcond=None)[0]
    for who in pd.unique(which):
        ix=np.where(which==who)[0]
        val,vec=np.linalg.eigh(V[np.ix_(ix,ix)])
        assert np.all(val>1e-8)
        u=(vec@np.diag(val**(-.5))@vec.T)@line[ix]
        basis.append(u@V[ix])
        scores.append(u@(V@y)[ix])
        for pos,m in enumerate((nested,X)):
            predict=m[ix]@np.linalg.lstsq(m[which!=who],y[which!=who],rcond=None)[0]
            sse[pos]+=np.sum((y[ix]-predict)**2)
    # Nonzero eigenvalues of the Gram matrix are squared singular values of basis.
    e=np.linalg.svd(np.array(basis),compute_uv=False)**2
    df=(e.sum()**2)/(e@e)
    se=np.linalg.norm(scores)
    rad=stats.t.isf(.025,df)*se
    return dict(mode=mode,test=test,others=','.join(extra),stays=n,patients=len(scores),slope=b[1],se=se,df=df,lower=b[1]-rad,upper=b[1]+rad,p=2*stats.t.sf(abs(b[1]/se),df),delta_R2=(v0@v0-y@(V@y))/np.sum((y-y.mean())**2),LOPO_gain=1-sse[1]/sse[0])
# Locked-case sensitivity uses complete medical and quality fields, even if absent from the fitted formula.
clinical=['history','prior','initiated','unknown']
quality=list(quality)
assays=['bc','fc','tv_shared']
roster=frame.dropna(subset=clinical+quality+assays+['POS','NEG'])
batch=[]
for mo in ('POS','NEG'):
    for test in assays:
        others=[f for f in assays if f!=test]
        covariates={'single':[], 'joint':others,'combined':others+quality+clinical}
        if test=='tv_shared':covariates.update(plus_bc=['bc'],plus_fc=['fc'],clinical=others+clinical,quality=others+quality)
        for key,conf in covariates.items():
            for kind,pop in [('common_complete',roster),('available',frame)]:
                batch.append(dict(scope=kind,formula=key,**cr2(pop,mo,test,conf)))
for b0,qi in zip(batch,stats.false_discovery_control([x['p'] for x in batch])):
    b0['q_delta_shared']=qi
save(batch,'fig5_full_shared_family')
done()

