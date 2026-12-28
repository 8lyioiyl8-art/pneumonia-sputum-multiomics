exec(open('common.py').read())
exec(part('assoc',102,140))
print('type',type(labs),list(labs)[:20],type(SH),list(SH)[:3],list(A),list(np.load(J/'H12_first.npz')))
print('check',list(old('S37j')),list(old('S37e')),list(old('S42a')),list(table(J/'out_edges.tsv.gz')))
print('hist',table(B/'history_per_admission_private.tsv').groupby(['group','state'],dropna=False).size().to_dict())
rr=[];r2=[]
for name,y in [('original_'+k,pd.Series(L['H']['CLINICAL_'+k])) for k in ['WBC','ALB','hsCRP']]+[(k,labs[k]) for k in labs]:
 yy=pd.Series(y).dropna().astype(float).to_frame('y')
 ix=yy.index.intersection(A.index)
 z=A.loc[ix].assign(y=yy.y,x=SH.Shannon).dropna(subset=['x','y'])
 w=z[z.adm.duplicated(False)].copy()
 for mode in ['first','within']:
  r=runone((name,mode,SH.Shannon,yy,yy*0+1,ix,False,''))
  if r is not None:rr.append([name,mode,len(ix),*r[1:4],*r[4][0]])
 ans=[name,len(z),z.pat.nunique(),len(w),w.pat.nunique(),w.adm.nunique()]
 wc=w[['x','y']]-w.groupby('adm')[['x','y']].transform('mean')
 ans+=[w.pat[wc.x.abs()>1e-10].nunique(),w.pat[wc.y.abs()>1e-10].nunique()]
 if w.pat.nunique()>=8:
  sl=fit(np.c_[np.ones(len(w)),wc.x],wc[['y']].values,w.pat.values)
  if sl is not None:ans+=list(sl[0])
 r2.append(ans)
z=pd.DataFrame(rr,columns='lab mode all n people vary beta se df lo hi p'.split())
z['source']=np.where(z.lab.str.startswith('original'),'original','expanded')
z['q']=z.groupby(['mode','source']).p.transform(bh)
key=z.lab.str.contains('White blood cell count|High-sensitivity C-reactive protein|Albumin \\(')&z.lab.str.contains('venous blood')
z.loc[key,'q3']=z.loc[key].groupby('mode').p.transform(bh)
print(save(z,'D13_labs').iloc[:6].to_string(index=False))
save(pd.DataFrame(r2,columns='lab eligible patients repeated people stays xvary yvary beta se df lo hi p'.split()),'D14_repeat')
