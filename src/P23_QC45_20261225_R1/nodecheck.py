exec(open('core.py').read())
arr=pd.DataFrame(np.load('early.npy'),index=nm.index,columns=nm.columns)
s=rd('results/review.tsv').set_index('ID')
ev=rd(svdir/'res/E13_final6f.tsv')
r=[]
for (ly,k),df in ev.groupby(['layer','代谢峰']):
 r.append([ly,k,len(df),df.same_sample.min(),df.same_sample.max(),df.all_observed.min(),df.all_observed.max(),(df.same_sample==df.all_observed).sum(),s.at[k,'nQC1'],s.at[k,'nQC2'],s.at[k,'qc'],s.at[k,'QCratio_post'],s.at[k,'rate_1'],s.at[k,'rate_2']])
out(pd.DataFrame(r,columns='layer peak rows nmin nmax omin omax complete qc1 qc2 rsd ratio rate1 rate2'.split()),'nodes')
s=s.reset_index()
r=[]
for name in ['fig2','fig6f','H12','history','drug','example','focus']:
 z=s[s[name]]
 r.append([name,len(z),sum(z.nQC1==0),sum(z.nQC2==0),sum((z.nQC1==0)|(z.nQC2==0)),sum((z.rho1.abs()>.6)|(z.rho2.abs()>.6)),sum(~z.QCratio_post.between(.9,1.1)),','.join(z.loc[(z.nQC1==0)|(z.nQC2==0),'ID']),','.join(z.loc[~z.QCratio_post.between(.9,1.1),'ID'])])
out(pd.DataFrame(r,columns='group n zero1 zero2 zeroEither absrho_gt6 ratio_out zeroIDs ratioIDs'.split()),'flags')
print('qc2',s.columns.tolist())
print(s[s.fig2|s.example][['ID','QCpost_1','QCpost_2','nQC1','nQC2']].round(4).to_string(index=False))
