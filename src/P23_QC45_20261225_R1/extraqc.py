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
print(s[s.fig2|s.example][['nQC1','nQC2','rho1','rho2','rate_1','rate_2']].round(3).to_string())
q=rd('results/paired.tsv')
print('discordance',q[(q.observed==0)|(q.mean_post*q.model_beta<0)|(q.mean_all_post*q.model_beta<0)][['ID','contrast','batch','observed','mean_post','mean_all_post','model_beta']].round(4).to_string(index=False))
print('by batch')
for b,g in q.groupby('batch'):
 print(b,g.observed.gt(0).sum(),(g.mean_post*g.model_beta>0).sum(),(g.mean_all_post*g.model_beta>0).sum(),g.sign_keep.min(),g.sign_keep.median(),g.sign_keep.max())
for c in ['fig2','rep','fig6f','example','history','drug','H12']:
 z=s[s[c]]
 print(c,'absrho>.6',sum((z.rho1.abs()>.6)|(z.rho2.abs()>.6)),sum((z.nQC1==0)|(z.nQC2==0)),sum(~z.QCratio_post.between(.9,1.1)))
print('fully',sum(s.rep & (s.paired_n==340)&s.QCcomplete))
print('focus',s.index[s.focus& ~s.QCratio_post.between(.9,1.1)].tolist())
print('hash',[(k.name,sha(k))for k in files+N])
