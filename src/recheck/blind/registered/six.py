from other import *
job=sys.argv[1]
counts=[];summary=[]
for k in ('PS','RS','RF'):
    fam='SPACE' if k=='PS' else 'REFERENCE'
    typ='MG_PATHWAYS' if k.endswith('F') else 'MG_SPECIES'
    rows,payload=prepare(k)
    fitcsv=read(dest/job/(k+'_refit.tsv'))
    p={a['hypothesis_id']:a for a in csv.DictReader(io.StringIO(fitcsv.decode()),delimiter='\t')}
    orig=saved(fam)
    audited=read(dest/'70000007/model_match.tsv')
    expected=next(z for z in csv.DictReader(io.StringIO(audited.decode()),delimiter='\t') if z['scope']==fam)
    assert int(expected['discoveries_changed'])==int(expected['opposite_signs'])==0
    chosen={}
    for x in orig:
        if not x['feature_identity'].startswith(typ+'|') or num(x['q'])==None or num(x['q'])>=.05: continue
        h=x['hypothesis_id'];uid,label=h.split(':')
        rr=[r for r,b in zip(rows,payload[uid]) if b is not None]
        assert p[h]['status']=='ESTIMATED' and len(rr)==int(p[h]['n'])==num(x['model_row_count'])
        unique=lambda r:len({s['patient'] for s in r})
        assert unique(rr)==int(p[h]['patients'])
        paired=fam=='SPACE'
        low={a['patient'] for a in rr if a['group']=='HDZ_control'}
        duos=defaultdict(set)
        for r in rr:
            duos[r['stay'],r['visit']].add(r['site'])
        paired_tot=sum(len(v)==2 for v in duos.values())
        chosen[uid]=paired_tot if paired else len(low)
        g=dict(scope=fam,feature_identity=x['feature_identity'],contrast=label,patients=unique(rr),admission_codes=len({a['stay'] for a in rr}),observations=len(rr),healthy_controls=len(low) if not paired else None,same_day_both=paired_tot if paired else None,same_day_one=len(duos)-paired_tot if paired else None)
        for step in ('R1','R2','R3'):
            block=[r for r in rr if r['visit']==step and r['group']!='HDZ_control']
            g[step+'_people']=unique(block)
            g[step+'_throat']=sum(r['site']=='throat' for r in block)
            g[step+'_sputum']=sum(r['site']=='sputum' for r in block) if paired else None
            g[step+'_both']=sum(len(v)==2 and visit==step for (_,visit),v in duos.items()) if paired else None
        g.update(effect=p[h]['beta'],lo=p[h]['lo'],hi=p[h]['hi'],p=p[h]['p'],q=x['q'])
        counts.append(g)
    for n,number in sorted(Counter(chosen.values()).items()):
        summary.append(dict(scope=fam,domain=typ,metric='same_day_both' if fam=='SPACE' else 'healthy_controls',n=n,unique_features_with_significant_terms=number))
write('significant_support_by_term',counts)
write('significant_support_histogram',summary)
write('six_site_interaction_support',[r for r in counts if r['scope']=='SPACE'])
seal()
