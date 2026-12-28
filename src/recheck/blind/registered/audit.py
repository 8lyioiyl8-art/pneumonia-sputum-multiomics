from util import *
classify=[];tally=[]
for k in cases:
    values=original(k)
    reg=registry(k)
    seen={r['hypothesis_id']:r for r in reg}
    ids=[r['hypothesis_id'] for r in values]
    def identity(row):
        uid=hashlib.sha256('|'.join([row['feature_identity'],row['analysis_set'],row['branch'],row['scope'],'']).encode()).hexdigest()
        return uid+':'+row['estimand_id']
    fields=['feature_identity','analysis_set','task_id','fdr_family']
    hits=sum(x['hypothesis_id'] in seen and all(x[y]==seen[x['hypothesis_id']][y] for y in fields) for x in values)
    counts=Counter(x['result_status'] for x in values)
    p=[num(x['p']) for x in values];q=[num(x['q']) for x in values]
    independent=bh(p)
    err=[abs(x-y) for x,y in zip(independent,q) if x is not None and y is not None]
    keycounts=Counter(x['feature_identity'].split('|')[0] for x in reg)
    totals=Counter(x['nonestimable_reason'] if x['result_status']!='ESTIMATED' else 'ESTIMATED' for x in values)
    classify.append(dict(scope=k,family=values[0]['fdr_family'],families=len(set(r['fdr_family'] for r in values)),registered=len(reg),lines=len(values),unique_registry=len(seen),unique_lines=len(set(ids)),missing=len(set(seen)-set(ids)),extra=len(set(ids)-set(seen)),uid_from_design_disagrees=sum(identity(r)!=r['hypothesis_id'] for r in reg),label_disagreement=len(values)-hits,features=len(set(x['feature_identity'] for x in reg)),species_rows=keycounts['MG_SPECIES'],pathway_rows=keycounts['MG_PATHWAYS'],denom_disagreement=sum(int(r['family_size'])!=len(reg) for r in values),estimated=counts['ESTIMATED'],unavailable=counts['NOT_ESTIMABLE'],p_status_conflict=sum((x is not None)!=(r['result_status']=='ESTIMATED') for x,r in zip(p,values)),q_presence_conflict=sum((x is None)!=(y is None) for x,y in zip(q,independent)),q_error_max=max(err,default=0),q_error_above_1e12=sum(x>1e-12 for x in err),significant=sum(x is not None and x<.05 for x in independent)))
    for code,n in totals.items():
        reason=code if code.startswith(('Mixed model','Fixed-effect','APPROVED','INSUFFICIENT','No ','Patient and admission','Below ','Singular','Outcome ','Random intercept','ESTIMATED','Unavailable')) else 'other'
        tally.append(dict(scope=k,status=reason,rows=n))
    print('completed',k,len(reg),len(values),keycounts)
write('registered_FDR',classify);write('historical_reasons',tally)
cmd,env=runtime()
v=subprocess.run(cmd+['-e','suppressPackageStartupMessages(library(lmerTest));cat(R.version.string,as.character(packageVersion("lmerTest")),as.character(packageVersion("lme4")),as.character(packageVersion("Rcpp")))'],env=env,capture_output=True,text=True)
print('R trial',v.returncode,v.stdout[-160:],v.stderr[-300:])
manifest['runtime']=v.stdout
seal()

