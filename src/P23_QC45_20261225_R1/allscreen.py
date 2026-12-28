exec(open('core.py').read())
w=openpyxl.load_workbook(files[2],read_only=True,data_only=True)
s0=pd.DataFrame(list(w.active.values)[1:],columns=['inj','name','group','order','batch']).set_index('name')
print('ord',rd(J/'out_M08.tsv.gz').id.tolist()==nm.index.tolist(),list(nm)==list(rd(N[0]))[1:],s0.loc[qc].order.tolist())
print('maxqc',abs(m.qc-sv).max())
arr=pd.DataFrame(np.load('early.npy'),index=nm.index,columns=nm.columns)
assert ((arr[ids.name].T.values>0)==ob[nm.index].values).all()
assert np.allclose(v[nm.index].values,np.log10(nm[ids.name].values.T))
rr=[]
for b in [1,2]:
 qq=s0.loc[qc].query("batch==@b").sort_values("order")
 for rnd,x in ids[ids.batch==b].groupby('rnd'):
  rr.append([b,rnd,x.pat.nunique(),x.adm.nunique(),len(x),x.order.min(),x.order.max(),len(qq),qq.order.min(),qq.order.max()])
out(pd.DataFrame(rr,columns='batch time people admissions samples minOrder maxOrder qc_n qc_first qc_last'.split()),'coverage')
s=rd('results/peaks.tsv').set_index('ID')
for b in [1,2]:
 qq=s0.loc[qc].query("batch==@b").sort_values("order")
 s['nQC'+str(b)]=(arr[qq.index]>0).sum(1)
 s['rho'+str(b)]=nm[qq.index].rank(axis=1).corrwith(qq.order.rank(),axis=1)
print('rho-diff',(s.rho1-s.orderQC_1).abs().max(),(s.rho2-s.orderQC_2).abs().max())
out(s[s.focus].reset_index(),'review')
r=[]
for b in [1,2]:
 t=s0.loc[qc].query("batch==@b").sort_values("order")
 x=arr[t.index]
 y=nm[t.index]
 s['zero'+str(b)]=x.eq(0).sum(1)
 s['NA'+str(b)]=x.isna().sum(1)
 s['unique'+str(b)]=y.nunique(axis=1)
 s['neg'+str(b)]=x.lt(0).sum(1)
s['batch_pass']=(s.QCpost_1<.30)&(s.QCpost_2<.30)
s['strict']=s.rep&s.QCcomplete&(s.qc<=.20)&s.QCratio_post.between(.9,1.1)&(s[['rho1','rho2']].abs().max(axis=1)<=.6)
s['batch_both']=(s.nQC1>0)&(s.nQC2>0)
out(s.reset_index(),'allcheck')
for key in ['rep','fig2','fig6f','H12','history','drug','example','focus']:
 g=s[s[key]]
 x=g[~g.batch_pass]
 print(key,len(x),sum(g.unique2==1),sum(g.unique1==1),sum(g.strict),x.index.tolist()[:12])
print(s.loc[s.focus&~s.batch_both,['zero2','NA2','unique2','neg2']].to_string())
print(s.loc[s.example,['rep','QCpre','qc','QCratio_pre','QCratio_post']].round(5).to_string())
print('onlyneg',s.loc[s.rep&~s.batch_both,['nQC1','nQC2']].eq(0).sum().to_dict())
print('all',s[['zero1','NA1','neg1','zero2','NA2','neg2']].sum().to_dict())
r=[]
for k in ['rep','fig2','fig6f','H12','history','drug','example','focus']:
 g=s[s[k]]
 r.append([k,len(g),sum(~g.batch_pass),sum(g.unique2==1),sum(g.unique1==1),sum(g.strict),sum(~g.batch_both),sum(g.nQC1==0),sum(g.nQC2==0),sum(~g.QCratio_post.between(.90,1.10)),sum((g.rho1.abs()>.6)|(g.rho2.abs()>.6))])
out(pd.DataFrame(r,columns='group count batch_RSD_ge30 const2 const1 strictRep noBatch zero1 zero2 ratio_out order_risk'.split()),'screen')
