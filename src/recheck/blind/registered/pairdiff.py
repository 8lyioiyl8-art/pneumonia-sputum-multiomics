from other import *
import zipfile
cases=extra
original=saved
job=sys.argv[1]
def data(job,sub):
    token=dest/job/(sub+'_refit.tsv')
    return list(csv.DictReader(io.StringIO(read(token,key=job+'_'+token.name).decode()),delimiter='\t'))
rows=[];dif=[];decision=[];inventory=[];state=[];summ=[]
reasons={'rankfit':'Rank-deficient fit','cov_psd':'Cluster covariance not positive semidefinite','uncertain':'Nonfinite coefficient or unusable covariance','support':'INSUFFICIENT_COMPLETE_PATIENTS_OR_OUTCOME_VARIATION','rank':'Fixed-effect design is rank deficient','df':'No residual information beyond fixed effects','indistinguishable':'Patient and admission intercepts indistinguishable; a prespecified simpler model is separate','intercept':'Random intercept not supported for admission_id','convergence':'Mixed model did not converge','singularity':'Singular random-effects fit; no automatic simplification','dfmissing':'Unavailable Satterthwaite degrees of freedom','REML_EXACT_CONSTANT_ERROR':'APPROVED_NO_FINITE_REML_SOLUTION_EXACT_ADMISSION_CONSTANT_RESPONSE'}
for k in cases:
    hist=original(k)
    parts=['PS','PF'] if k=='SPACE' else ['RS','RF']
    calc=sum([data(job,s) for s in parts],[])
    obs={r['hypothesis_id']:r for r in calc}
    assert len(obs)==len(calc) and set(obs)==set(x['hypothesis_id'] for x in hist)
    matched=[obs[r['hypothesis_id']] for r in hist]
    errors=sum(x['status'] not in reasons and x['status']!='ESTIMATED' for x in matched)
    vals=[num(x['p']) for x in matched]
    q=bh(vals) if errors==0 else [None]*len(hist)
    cnt=Counter();err=defaultdict(list);pairs=Counter()
    for h,x,adj in zip(hist,matched,q):
        x['q']=adj
        status=x['status']; known=h['result_status']=='ESTIMATED'; valid=status=='ESTIMATED'
        hs='ESTIMATED' if known else h['nonestimable_reason']
        if hs not in reasons.values() and hs!='ESTIMATED':hs='unknown'
        pairs[hs,status]+=1
        cnt['historic']+=known; cnt['refit']+=valid
        cnt['both']+=known and valid
        cnt['registry_NE_only']+=valid and not known
        cnt['refit_NE_only']+=known and not valid
        cnt['other_NE_reason']+=not known and not valid and reasons.get(status)!=hs
        oldq=num(h['q']);sigA=(oldq!=None and oldq<.05);sigB=(adj!=None and adj<.05)
        cnt['sigA']+=sigA;cnt['sigB']+=sigB;cnt['sig_diff']+=sigA!=sigB
        if known and valid:
            cnt['support_diff']+=any(num(h[a])!=num(x[b]) for a,b in [('model_row_count','n'),('patient_count','patients'),('admission_count','admissions')])
            cnt['sample_or_pair_diff']+=num(h['sample_or_pair_count'])!=num(x['observations'])
            cnt['opposite_sign']+=num(h['effect'])*num(x['beta'])<0
        bad=known!=valid or (not valid and reasons.get(status)!=hs)
        mismatch=False
        for a,b in [('effect','beta'),('ci_lower','lo'),('ci_upper','hi'),('p','p'),('q','q')]:
            xx,yy=num(h[a]),num(x[b])
            if known and valid and xx is not None and yy is not None:
                er=abs(xx-yy);err[a].append(er)
                mismatch|=er>1e-8
        obj=dict(scope=k,feature=h['feature_identity'],contrast=h['hypothesis_id'].split(':')[-1],old_status=hs,new_status=status,refit_observations=x['n'],refit_patients=x['patients'],refit_stays=x['admissions'],old_effect=h['effect'],effect=x['beta'],old_lo=h['ci_lower'],lo=x['lo'],old_hi=h['ci_upper'],hi=x['hi'],old_p=h['p'],p=x['p'],old_q=h['q'],q=adj)
        if bad or mismatch or (sigA!=sigB and not errors):dif.append(obj)
        if sigA or sigB:inventory.append(obj)
    summ.append(dict(scope=k,hypotheses=len(hist),registered_estimates=cnt['historic'],refit_estimates=cnt['refit'],both_estimated=cnt['both'],refit_only=cnt['registry_NE_only'],legacy_only=cnt['refit_NE_only'],nonestimate_reason_diffs=cnt['other_NE_reason'],tool_errors=errors,support_diffs=cnt['support_diff'],sample_pair_diffs=cnt['sample_or_pair_diff'],opposite_signs=cnt['opposite_sign'],old_sig=cnt['sigA'],refit_sig=cnt['sigB'] if not errors else None,discoveries_changed=cnt['sig_diff'] if not errors else None))
    for a,z in sorted(err.items()):
        rows.append(dict(scope=k,field=a,both_finite=len(z),max_absolute=max(z),above_1e_12=sum(v>1e-12 for v in z),above_1e_8=sum(v>1e-8 for v in z),above_1e_6=sum(v>1e-6 for v in z),above_1e_4=sum(v>1e-4 for v in z)))
    for (hs,ns),n in pairs.items():
        state.append(dict(scope=k,historical=hs,now=ns,hypotheses=n))
    print('checked',k,summ[-1],flush=True)
write('model_match',summ);write('max_abs_difference',rows)
write('decision_ledger',state)
if decision:write('explicit_start',decision)
if inventory:write('FDR_under_005',inventory)
if dif:write('all_difference_cases_above_1e_8',dif)
timelines=[]
for k,fam in (('PF','SPACE'),('RF','REFERENCE')):
    chain=doc(prod/f'FORMAL_P2302_NEW_SOURCE_FUNCTION_{fam}_UNADJUSTED_R1/attempt_0001/_runtime/prepared_function.json')
    archive=zipfile.ZipFile(io.BytesIO(read(chain['prepared_archive'])))
    check_rows,check_payload=prepare(k)
    after=[];issues=0
    for uid,values in check_payload.items():
        src=json.loads(archive.read(f'{fam}/fit_inputs/{uid}.json'))
        records=src['records']
        assert len(records)==len(check_rows)
        issues+=sum(a['source_detection_id']!=b['id'] or a['age_years']!=b['age'] or a['sex']!=b['sex'] or a['original_round']!=b['visit'] or a['within_round_sampling_offset']!=b['offset'] or a['round_reference_group']!=b['group'] or a['sample_site']!=b['site'] or a['pair_id']!=b['pair'] for a,b in zip(records,check_rows))
        after.append(sum(a['molecular_outcome']!=v for a,v in zip(records,values)))
    timelines.append(dict(family=fam,models=len(after),observations_per_model=len(check_rows),outcome_value_differences=sum(after),identity_covariate_order_diffs=issues))
write('source_closure',timelines)
seal()
