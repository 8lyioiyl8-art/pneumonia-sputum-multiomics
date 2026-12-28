from util import *
from datetime import date
from statistics import median
import gc
extra={'SPACE':'P2302_SPACE*all_registered_results.tsv','REFERENCE':'P2302_REFERENCE*all_registered_results.tsv'}
def saved(tag):
    f=next(tables.glob(extra[tag]))
    return list(csv.DictReader(io.StringIO(read(f).decode("utf-8-sig")),delimiter="\t"))
def prereg(tag):
    path=prod/f'FORMAL_P2302_{tag}_MAIN_MERGE_R1/attempt_0002/product/tables/hypothesis_registry.json'
    return doc(path,tag+'_registered_hypotheses')
contract=json.loads(read(stage/'engineering_formal_p2302_successor_01/inputs/formal_model_contract.json','52b26492d69dcf808d42aa59696e94efbe0a231d427991f53457d69034300f58'))
source=contract['science_inputs']
read(contract['r_statistics_code'])
read(contract['original_code']['four_project_p23_models_r47.py'])
read(contract['original_code']['four_project_p23_models_r48.py'])
reference_sets=['HDZ咽拭子参照','第一轮肺炎咽拭子','第二轮肺炎咽拭子','第三轮肺炎咽拭子']
def prepare(k):
    reg=doc(source['longitudinal_feature_registry'])
    c={r['admission_id']:r for r in doc(source['clinical'])}
    md=doc(source['metadata'])
    det={x['detection_id']:x for x in md['detections']}
    paired=k.startswith('P')
    scope='同日咽痰至少1轮' if paired else reference_sets[0]
    role='main' if paired else 'shared_reference'
    branch='site_round_interaction' if paired else 'same_site_control'
    members={(x['analysis_set'],x['admission_id']):x for x in md['memberships'] if x['membership']=='纳入'}
    rows=[];centers=defaultdict(dict)
    for target in ([scope] if paired else reference_sets):
        for row in md['pair_members']:
            if row['analysis_set']!=target or row['membership']!='纳入' or row['modality']!='宏基因组':continue
            stay=row['admission_id']; mr=members.get((target,stay)); loc=row['detection_id']
            if not mr: continue
            t=c[stay]
            assert row['patient_id']==t['patient_id']==mr['patient_id'] and mr['pair_id']==row['pair_id'] and det[loc]['sample_id']==row['sample_id'] and det[loc]['admission_id']==stay
            rnd={'第一轮':'R1','第二轮':'R2','第三轮':'R3'}[row['analysis_round']]
            elapsed=(date.fromisoformat(row['sample_time'][:10])-date.fromisoformat(t['admission_time'][:10])).days if row['sample_time'] and t.get('admission_time') else None
            if elapsed!=None:centers[rnd].setdefault(stay,elapsed)
            gender={'Female':'female','Male':'male','female':'female','male':'male','女':'female','男':'male'}.get(t['sex'])
            site={'痰液':'sputum','咽拭子':'throat'}[row['sample_type']]
            group='HDZ_control' if target==reference_sets[0] else 'pneumonia_'+rnd
            rows.append(dict(visit=rnd,age=float(t['age_years']) if t.get('age_years') not in ('',None) else None,sex=gender,day=elapsed,patient=row['patient_id'],stay=stay,id=loc,sample=row['sample_id'],pair=str(row['pair_id']),site=site,group=group,dt=(row.get('sample_time') or '')[:10]))
    for row in rows:row['offset']=row['day']-median(centers[row['visit']].values()) if paired and row['day']!=None else None
    assert len({t['id'] for t in rows})==len(rows)
    if paired:
        bins=defaultdict(list)
        for r in rows:bins[r['stay'],r['visit'],r['pair']].append(r)
        assert all(len(z)==2 and len({x['dt'] for x in z})==1 and bool(z[0]['dt']) and {x['site'] for x in z}=={'sputum','throat'} for z in bins.values())
    else:
        assert {x['site'] for x in rows}=={'throat'}
    del md,det,c,members
    gc.collect()
    src='MG_SPECIES' if k.endswith('S') else 'MG_PATHWAYS'
    fields=reg['source_measurement_artifacts'][src]
    if src=='MG_PATHWAYS':
        hx=doc(base/'p2302_new_source_original_main_input_prepare_20261205_R1/package.json')
        r=doc(hx['new_bundle'],'adopted_HUMAnN_receipt')
        assert hx['new_bundle']['sha256']=='03b2db34a09d33b9f5e751a347a18768211d2490d2dc6880f589ee5190db02b8'
        fields=dict(matrix=r['matrix'],mapping=r['detection_mapping'])
    mapping=doc(fields['mapping'],k+'_map')
    reverse={r['detection_id']:r['sample_id'] for r in mapping}
    assert all(reverse.get(r['id'])==r['sample'] for r in rows)
    requested=set(reg['source_feature_ids'][src])
    raw=read(fields['matrix'],key=k+'_quantity')
    inp=csv.reader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t')
    head=next(inp)
    assert len(set(head))==len(head)
    pos=[head.index(r['id']) for r in rows]
    payload={}
    for arr in inp:
        if arr[0] not in requested: continue
        uid=hashlib.sha256('|'.join((src,arr[0],scope,branch,role,'')).encode()).hexdigest()
        x=[math.log2(float(arr[j])+1e-6) if arr[j] else None for j in pos]
        assert all(y is None or math.isfinite(y) for y in x)
        payload[uid]=x
    assert len(requested)==len(payload)
    del raw
    manifest[k]={'matrix_role':src,'scope':role,'observations':len(rows),'patients':len(set(x['patient'] for x in rows)),'stays':len(set(x['stay'] for x in rows)),'features':len(payload),'uid_set_sha256':hashlib.sha256('\n'.join(sorted(payload)).encode()).hexdigest()}
    print(k,manifest[k],flush=True)
    return rows,payload
def send(pipe,k,rows,payload):
    pipe.write(f'{k}\t{len(rows)}\t{len(payload)}\n')
    for row in rows:
        pipe.write('\t'.join(str(row[key]) if row[key]!=None else 'NA' for key in ('visit','age','sex','day','patient','stay','offset','pair','site','group'))+'\n')
    for uid,v in payload.items():pipe.write(uid+'\t'+'\t'.join(str(x) if x is not None else 'NA' for x in v)+'\n')
    pipe.flush()
def describe(tag,rr):
    combos=[('all',rr)]
    if tag.startswith('P'):
        combos.extend((g,[r for r in rr if r['visit']==g]) for g in ('R1','R2','R3'))
    else:
        combos.extend((g,[r for r in rr if r['group']==g]) for g in ('HDZ_control','pneumonia_R1','pneumonia_R2','pneumonia_R3'))
        combos.append(('all_pneumonia',[r for r in rr if r['group']!='HDZ_control']))
    for group,z in combos:
        p={r['patient'] for r in z}
        yield dict(scope=tag,group=group,n=len(z),subjects=len(p),admission_codes=len({r['stay'] for r in z}),distinct_pair_codes=len({r['pair'] for r in z}),stay_visit_units=len({(r['stay'],r['visit']) for r in z}),missing_age_sex=sum(r['age'] is None or r['sex'] is None for r in z),overlap_controls_pneumonia=len({r['patient'] for r in z if r['group']=='HDZ_control'}&{r['patient'] for r in z if r['group']!='HDZ_control'}))
if __name__=='__main__':
    dry=sys.argv[1]=='dry'
    res=[]
    if not dry:
        cmd,env=runtime();proc=subprocess.Popen(cmd+['--file='+str(dest/'anatomic.R'),'--args',str(out)],stdin=subprocess.PIPE,text=True,env=env,cwd=out)
    for k in ('PF','PS','RF','RS'):
        rows,values=prepare(k)
        res.extend(describe(k,rows))
        if dry:
            tg='SPACE' if k.startswith('P') else 'REFERENCE'
            keys={r['unit_id'] for r in prereg(tg) if r['feature_identity'].startswith(manifest[k]['matrix_role']+'|')}
            assert keys==values.keys()
        else:send(proc.stdin,k,rows,values)
        del rows,values
    if not dry:
        proc.stdin.close()
        assert proc.wait()==0
    write('patient_scopes',res);seal()

