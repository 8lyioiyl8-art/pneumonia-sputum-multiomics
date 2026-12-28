exec(open('common.py').read())
t=pd.read_pickle('events_private.pkl')
o=old('S37d')
o['gap']=o.gap.astype(str)
print(o.shape,len(t))
z=t.drop(columns=["episode"]).rename(columns={'person_old':'person','stay_old':'episode','joint':'robust','covered':'cov','five':'ab','switch':'swap'}).copy()
z['both']=z.nsp>=2
rr=[]
for k in o:
 x=o[k].to_numpy();y=z[k].to_numpy()
 equal=x==y if x.dtype==object else np.isclose(x.astype(float),y.astype(float),rtol=1e-7,atol=1e-9,equal_nan=True)
 rr.append(['S37d',k,len(x),int(equal.sum())])
e=old('S37e');print('summ',e.tail(2).to_string(index=False))
sub=table(dest/'A07_path.tsv').set_index('path')
for label in ['S37h','S37i']:
 ix=old(label).set_index('path')
 print(label,len(ix),len(sub))
 for k,j in [('events','events'),('AB','AB'),('BA','BA'),('people','patients'),('both_people','sameperson_people'),('return_episodes','return_stays'),('robust','strict3'),('mag','MAG')]:
  if k in ix:rr.append([label,k,len(ix),int((ix[k]==sub[j].reindex(ix.index)).sum())])
 if label=='S37h':rr.append([label,'two_returns',len(ix),int((ix.ABA_episodes+ix.BAB_episodes==sub.returns.reindex(ix.index)).sum())])
u=pd.concat([old('S42d'),old('S42f')],ignore_index=True)
print('6f',u.groupby(['layer','s1','s2']).agg(n=('edge1','size'),e1=('edge1','nunique'),e2=('edge2','nunique'),both=('both',lambda a:(a==2).sum()),new=('new','sum')).to_string()[:900])
q=table('P23_Q6f_key.tsv')
z=q.merge(u,left_on=['关联1','关联2'],right_on=['edge1','edge2'],how='left')
for c,k in [('横轴斜率','beta1'),('纵轴斜率','beta2'),('共同标本数组或份','same_sample'),('三项均实测组或份','all_observed')]:
 rr.append(['S42df',c,len(z),np.isclose(z[c],z[k]).sum()])
save(pd.DataFrame(rr,columns='source variable n equal'.split()),'E05_compare')
print('fig6',len(z),z.layer.value_counts().to_dict(),z.groupby(['layer','s1','s2'])[['edge1','edge2','same_sample','people']].nunique().to_string())
save(u.groupby(['layer','s1','s2','node','both'],dropna=False).agg(rows=('edge1','size'),unique1=('edge1','nunique'),unique2=('edge2','nunique'),minShared=('same_sample','min'),maxShared=('same_sample','max')).reset_index(),'E06_network')
print('nodes',u.groupby(['layer','s1','s2']).size().nlargest(6))
print('link',z[z.layer=='within'][['left1orig','right1orig','left2orig','right2orig']].drop_duplicates(['right2orig']).head().to_string(index=False))
print('37j',old('S37j').head(1).to_string(index=False)[:450])
print('37k',old('S37k').head(1).to_string(index=False)[:450])
print('S42f',old('S42f').head(1).to_string(index=False)[:470])
