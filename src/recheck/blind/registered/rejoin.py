from util import *
from datetime import date
from statistics import median
import gc
def prepare(k):
    if k in ('SM','SC','SE'):
        rf=stage/'products/P2301_FEATURE_REGISTRY_R48/attempt_0001/product/feature_registry.json'
    elif k.startswith('F'):
        rf=base/'p2301_function_original_adapter_20261204_R1/function_component_registry.json'
    else:
        rf=stage/'products/FORMAL_P2302_FEATURE_REGISTRY_R48/attempt_0001/product/feature_registry.json'
    reg=doc(rf,k+'_prefit_universe')
    clinical=doc(doc(stage/'products/P2301_FIT_REGISTER_R48/attempt_0002/_runtime/model.json')['inputs']['clinical'])
    c={x['admission_id']:x for x in clinical}
    md=doc(reg['metadata'],k+'_C01')
    det={x['detection_id']:x for x in md['detections']}
    anchor='肺炎咽拭子至少2轮' if k.startswith('T') else '痰双组学至少两轮'
    scope='痰双组学三轮完整' if k in ('SC','FC') else anchor
    role='complete' if k in ('SC','FC') else 'elapsed' if k in ('SE','FE') else 'main'
    branch='elapsed_day_sensitivity' if role=='elapsed' else 'original_round_longitudinal'
    members={(x['analysis_set'],x['admission_id']):x for x in md['memberships'] if x['membership']=='纳入'}
    centers=defaultdict(dict);rows=[]
    for row in md['pair_members']:
        if row['analysis_set'] not in {anchor,scope} or row['membership']!='纳入' or row['modality']!='宏基因组':continue
        stay=row['admission_id']; mr=members.get((row['analysis_set'],stay)); loc=row['detection_id']
        if not mr: continue
        t=c[stay]; assert row['patient_id']==t['patient_id']==mr['patient_id'] and mr['pair_id']==row['pair_id'] and det[loc]['sample_id']==row['sample_id'] and det[loc]['admission_id']==stay
        rnd={'第一轮':'R1','第二轮':'R2','第三轮':'R3'}[row['analysis_round']]
        elapsed=(date.fromisoformat(row['sample_time'][:10])-date.fromisoformat(t['admission_time'][:10])).days
        if row['analysis_set']==anchor:centers[rnd][stay]=elapsed
        if row['analysis_set']==scope:
            gender={'Female':'female','Male':'male','female':'female','male':'male','女':'female','男':'male'}.get(t['sex'])
            rows.append(dict(visit=rnd,age=float(t['age_years']) if t['age_years'] else None,sex=gender,day=elapsed,patient=row['patient_id'],stay=stay,id=loc,sample=row['sample_id']))
    for row in rows:row['offset']=row['day']-median(centers[row['visit']].values())
    assert len({t['id'] for t in rows})==len(rows)
    del md,clinical,det,c,members
    gc.collect()
    src='MG_SPECIES' if k[0]=='S' or k=='TS' else 'MG_PATHWAYS'
    fields=reg['source_measurement_artifacts'][src]
    if k=='TF':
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
        pipe.write('\t'.join(str(row[key]) if row[key]!=None else 'NA' for key in ('visit','age','sex','day','patient','stay','offset'))+'\n')
    for uid,v in payload.items():pipe.write(uid+'\t'+'\t'.join(str(x) if x is not None else 'NA' for x in v)+'\n')
    pipe.flush()
if __name__=='__main__':
    cmd,env=runtime()
    check=sys.argv[1]=='dry'
    summary=[]
    if not check:
        proc=subprocess.Popen(cmd+['--file='+str(dest/'mixed.R'),'--args',str(out)],stdin=subprocess.PIPE,text=True,env=env,cwd=out)
    for k in sys.argv[2:]:
        rows,payload=prepare(k)
        if check:
            expected={i['unit_id'] for i in registry(k if k[0]!='T' else 'TH') if i['feature_identity'].startswith(manifest[k]['matrix_role']+'|')}
            data={'group':k,'models':len(payload),'matches_registry':len(expected & payload.keys()),'full_support_design_candidates':0,'admission_constant_candidates':0}
            for uid,x in payload.items():
                nonmissing=[t for t,val in zip(rows,x) if val is not None]
                n=len(nonmissing); adm=len(set(r['stay'] for r in nonmissing))
                if len(set(r['patient'] for r in nonmissing))<adm<n and len({v for v in x if v is not None})>1:
                    data['full_support_design_candidates']+=1
                    if len(set((r['stay'],v)for r,v in zip(rows,x)if v is not None))==adm:data['admission_constant_candidates']+=1
            print(k,data);summary.append(data)
        else:
            send(proc.stdin,k,rows,payload)
        del rows,payload
    if check:write('scopes',summary)
    else:
        proc.stdin.close();assert proc.wait()==0
    seal()

