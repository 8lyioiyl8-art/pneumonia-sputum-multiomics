exec(open('core.py').read())
print('cols',m.columns.tolist(),A.columns.tolist(),ids.columns.tolist())
print('QC',qc[:2],qc[-2:])
print('id',ids.head(1).to_string(index=False)[:340])
s=openpyxl.load_workbook(files[2],read_only=True,data_only=True)
for k in s:
 print('sheets',k.title,k.max_row,k.max_column)
 for i,t in enumerate(k.values):
  print(t[:15])
  if i>1:break
print([p.name for p in D.glob('*')][:33])
print('meta',[(p.name,p.stat().st_size)for p in R.glob('*.xlsx')])
print('QC scripts',list(svdir.glob('*.docx')))
for path in sorted(Path('input').rglob('*.xlsx')):
 w=openpyxl.load_workbook(path,data_only=True,read_only=True)
 a0=w.active
 it=a0.values;h=list(next(it))[1:]; rr=list(it)
 assert [k[0] for k in rr]==h and len(set(h))==373 and set(h)==set(nm.columns)
 z=pd.DataFrame([k[1:] for k in rr],index=h,columns=h).loc[nm.columns,nm.columns].astype(float)
 print(path,z.shape,z.min().min(),z.max().max(),np.abs(z.values-z.values.T).max(),np.diag(z.values).min(),np.isnan(z.values).sum())
 z.to_pickle(path.stem[-3:]+('post' if 'SERRF' in str(path) else 'pre')+'.pkl')
 w.close()
print('MODE',pd.crosstab(m['mode'],m.rep))
print('sv',rd(svdir/'res/E17_C03.tsv').columns)
