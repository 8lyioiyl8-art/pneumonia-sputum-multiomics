from rebuild import *
dims=[dimensions('all_sputum',U)]
pats=defaultdict(list); adjacent=[]
for v in ('R1','R2','R3'):
    dims.append(dimensions(v,A.index[A.visit.eq(v)]))
    dims[-1]['shannon_median']=A[A.visit.eq(v)].shannon.median()
for g in ('12','23','13'):
    both=[(s['R'+g[0]],s['R'+g[1]]) for s in stays.values() if set('R'+e for e in g)<=s.keys()]
    if g!='13':adjacent.extend(both)
    dims.append(dimensions('paired_'+g,[s[0] for s in both]))
    dims[-1]['switch']=sum(top[i]!=top[j] for i,j in both)
dims.append(dimensions('adjacent',[i for i,j in adjacent]))
for s in stays.values():
    if len(s)!=3:continue
    a,b,c=[top[s['R'+v]] for v in '123']
    label=('AAA' if a==b==c else 'ABA' if a==c else 'ABB' if b==c else 'AAB' if a==b else 'ABC')
    pats[label].append(s['R1'])
dims+=[dimensions('triple',sum(pats.values(),[]))]+[dimensions(k,pats[k]) for k in ['AAA','ABA','ABB','AAB','ABC']]
dims.append(dimensions('single_switch',pats['ABB']+pats['AAB']))
save(dims,'fig1')
def independent(y,adjust=True,screen=False):
    dd=A.assign(response=y).dropna(subset=['response','shannon']).sort_values(['time','stay']).drop_duplicates('who')
    f=['shannon','age','male','day']+(['b2'] if adjust else [])
    if screen:f=[k for k in f if k=='shannon' or dd[k].nunique()>1]
    n=len(dd); X=np.column_stack((np.ones(n),dd[f].to_numpy(dtype=float))); p=X.shape[1]
    if n<max(20,5*(p-1)) or np.linalg.matrix_rank(X)<p:return None
    yy=dd.response.to_numpy(dtype=float)
    Q,R=np.linalg.qr(X)
    b=np.linalg.solve(R,Q.T@yy)
    h=np.diag(Q@Q.T)
    if h.max()>=1-1e-8:return None
    scale=(yy-X@b)/(1-h)
    S=np.linalg.solve(R,Q.T*scale)
    se=np.sqrt((S@S.T)[1,1]); coef=b[1]
    delta=stats.t.isf(.025,n-p)*se
    return dict(n=n,df=n-p,beta=coef,se=se,lo=coef-delta,hi=coef+delta,p=2*stats.t.sf(abs(coef/se),n-p))
labs=freeze('clin.pkl')[3]
keynames={'WBC':'White blood cell count','hsCRP':'High-sensitivity C-reactive protein','ALB':'Albumin (bromocresol green method)'}
out=[]
for how in ('legacy','expanded'):
    for adjust in (False,True):
        family=[]
        for name,field in keynames.items():
            col=next(n for n in labs if n.startswith(field+'|') and n.endswith('venous blood'))
            yy=pd.Series(L['H']['CLINICAL_'+name]) if how=='legacy' else labs[col]
            family.append(dict(lab=name,scope=how,batch_adjusted=adjust,**independent(yy,adjust)))
        for row,q in zip(family,stats.false_discovery_control([d['p'] for d in family])):
            row['q3']=q
            out.append(row)
screen={k:m for k in labs if (m:=independent(labs[k],False,True))}
assert all(np.isfinite(e['p']) for e in screen.values())
corrected=dict(zip(screen,stats.false_discovery_control([e['p'] for e in screen.values()])))
for o in out:
    if o['scope']=='expanded' and not o['batch_adjusted']:
        key=next(n for n in labs if n.startswith(keynames[o['lab']]+'|') and n.endswith('venous blood'))
        o['n_screen']=len(screen);o['q_screen']=corrected[key]
save(out,'fig6c_HC3')
done()
