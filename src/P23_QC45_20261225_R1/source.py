exec(open('core.py').read())
from lxml import etree as et
import re
src=R/'metabolomics_merge_data_raw_unfiltered_filtered.xlsx'
print('fingerprint',sha(src))
zf=zipfile.ZipFile(src)
ss=[''.join(x.itertext())for x in et.fromstring(zf.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in zf.namelist()else[]
data=[];mat=[]; tar=set(nm.index)
def dec(x):
 t=x.get('t');w=x.find('{*}v')
 return ''.join(x.itertext()) if t=='inlineStr' else None if w is None else ss[int(w.text)] if t=='s' else w.text
for k in range(1,3):
 for _,row in et.iterparse(zf.open('xl/worksheets/sheet%d.xml'%k),tag='{*}row',events=['end'],huge_tree=True):
  key=dec(row[0]) if len(row) else None
  if row.get('r')=='1' or key in tar:
   vals={re.sub('[0-9]','',e.get('r')):dec(e)for e in row}
   if row.get('r')=='1':
    hv={v:k for k,v in vals.items()}
    assert set(nm.columns)<=set(hv)
   else:
    data.append([key,vals.get('B'),vals.get('C'),vals.get('D')])
    mat.append([vals.get(hv[c])for c in nm.columns])
  row.clear()
  while row.getprevious() is not None:del row.getparent()[0]
 print('sheet',k,len(data))
t=pd.DataFrame(data,columns=['ID','rt','mz','name']).set_index('ID')
print('IDs',len(t),t.index.nunique(),len(tar-set(t.index)))
assert t.index.is_unique and set(t.index)==tar
x=pd.DataFrame(mat,index=t.index,columns=nm.columns).apply(pd.to_numeric,errors='coerce').reindex(nm.index)
t=t.reindex(m.index)
for o,b in [('rt','RT [min]'),('mz','m/z')]:
 print(o,np.nanmax(abs(t[o].astype(float)-m[b].astype(float))))
 assert np.allclose(t[o].astype(float),m[b].astype(float),atol=1e-7,rtol=1e-9)
print('name',t.name.eq(m.Name).sum())
print('obs mismatches',np.count_nonzero((x.loc[:,ids.name].T.values>0)!=ob[m.index].values))
print('complete',x[qc].gt(0).all(axis=1).sum(),x.gt(0).all(axis=1).sum())
x.to_pickle('upstream.pkl')
