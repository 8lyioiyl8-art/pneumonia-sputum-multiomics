from quant import *
spec=doc(stage/'products/FORMAL_P2302_LONGITUDINAL_FIXED_START_MODEL_R1/attempt_0001/product/native_spec.json')
assert spec['explicit_start_theta']==[1,1]
key="4a7720b9fba4f0755416ff32dc395619dc96f381af92a83967034fb488a7ef8f"
for k in ('TS','TF'):
    rows,allx=prepare(k)
    if key in allx:break
assert key in allx
cmd,env=runtime()
process=subprocess.Popen(cmd+['--file='+str(dest/'approved.R'),'--args',str(out)],stdin=subprocess.PIPE,text=True,env=env,cwd=out)
send(process.stdin,k,rows,{key:allx[key]})
process.stdin.close()
assert process.wait()==0
manifest['only_model_uid']=key
manifest['theta']=spec['explicit_start_theta']
seal()
