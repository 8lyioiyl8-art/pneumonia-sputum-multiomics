from other import *
import statistics as st
def traced(tag):
    f=dest/sys.argv[1]/(tag+'_refit.tsv')
    return {r['hypothesis_id']:r for r in csv.DictReader(io.StringIO(read(f).decode()),delimiter='\t')}
total=[]
denom=[]
cross=[]
for tag,family in [('PF','SPACE'),('PS','SPACE'),('RF','REFERENCE'),('RS','REFERENCE')]:
    rr,values=prepare(tag)
    kind=manifest[tag]['matrix_role']
    before=saved(family)
    original=[x for x in before if x['feature_identity'].startswith(kind+'|')]
    now=traced(tag)
    sub=defaultdict(list)
    for item in original:
        key=item['hypothesis_id'];uid,term=key.split(':')
        sub[term].append(item)
        if now[key]['status']=='ESTIMATED':
            keep=[a for a,b in zip(rr,values[uid]) if b is not None]
            assert len(keep)==int(now[key]['n'])
    for term,tests in sub.items():
        have=[r for r in tests if now[r['hypothesis_id']]['status']=='ESTIMATED']
        significant=[r for r in have if num(r['q'])!=None and num(r['q'])<.05]
        total.append(dict(family=family,kind=kind,term=term,all_in_combined_family=len(before),registered=len(tests),estimated=len(have),unestimable=len(tests)-len(have),original_sig_on_estimated=len(significant)))
    estim={x['hypothesis_id'].split(':')[0] for x in original if now[x['hypothesis_id']]['status']=='ESTIMATED'}
    sig={x['hypothesis_id'].split(':')[0] for x in original if num(x['q'])!=None and num(x['q'])<.05}
    for what,models in [('estimated',estim),('q_below_005_any',sig)]:
        if not models:continue
        scopes=defaultdict(list)
        for model in models:
            selected=[r for r,amount in zip(rr,values[model]) if amount is not None]
            scopes['available_observations'].append(len(selected))
            scopes['all_subjects'].append(len({r['patient'] for r in selected}))
            if family=='SPACE':
                counts=Counter((x['stay'],x['visit']) for x in selected)
                scopes['two_measured_sites'].append(sum(n==2 for n in counts.values()))
                scopes['single_measured_site'].append(sum(n==1 for n in counts.values()))
                scopes['distinct_pair_codes'].append(len({x['pair'] for x in selected}))
            else:
                for g in ('HDZ_control','pneumonia_R1','pneumonia_R2','pneumonia_R3'):
                    scopes[g+'_subjects'].append(len({x['patient'] for x in selected if x['group']==g}))
        for measure,v in scopes.items():
            denom.append(dict(family=family,kind=kind,models=what,n=len(v),measure=measure,minimum=min(v),median=st.median(v),maximum=max(v)))
    if tag=='RF':
        a={r['patient'] for r in rr if r['group']=='HDZ_control'}
        b={r['patient'] for r in rr if r['group']!='HDZ_control'}
        md=doc(source['metadata'])
        for label in ['痰双组学至少两轮','痰双组学三轮完整','肺炎咽拭子至少2轮','同日咽痰至少1轮']:
            z=[r for r in md['pair_members'] if r['modality']=='宏基因组' and r['analysis_set']==label and r['membership']=='纳入']
            people={r['patient_id'] for r in z}
            cross.append(dict(scope=label,observations=len(z),subjects=len(people),also_HDZ=len(a&people),also_pneumonia_reference=len(b&people)))
write('hypotheses_by_assay_and_term',total)
write('observed_support_by_feature',denom)
write('control_overlap',cross)
seal()
