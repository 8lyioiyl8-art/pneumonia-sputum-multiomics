import os,zipfile,openpyxl,io,copy,hashlib,sys,re
from pathlib import Path
assert os.environ['SLURM_JOB_ID']
with zipfile.ZipFile("rt8.zip")as old,zipfile.ZipFile('tabs9.zip','w',8)as out:
 for n in old.namelist():
  b=old.read(n)
  if n=='Table1.xlsx':
   w=openpyxl.load_workbook(io.BytesIO(b));s=w.active
   from openpyxl.worksheet.cell_range import CellRange
   merged=[str(x)for x in s.merged_cells.ranges]
   for x in merged:s.unmerge_cells(x)
   s.insert_rows(4)
   for x in merged:
    a=CellRange(x);a.shift(row_shift=1);s.merge_cells(str(a))
   for j,v in enumerate(('女性','33（30.0%）','14（46.7%）'),1):
    s.cell(4,j).value=v;s.cell(4,j)._style=copy.copy(s.cell(3,j)._style)
   for k,v in [(1,'人口学特征'),(5,'肺炎患者临床特征'),(8,'0种'),(9,'1种'),(10,'≥2种')]:s.cell(k,1).value=v
   s.row_dimensions[4].height=s.row_dimensions[3].height
   w.save('table9.xlsx');b=Path('table9.xlsx').read_bytes()
  elif n.endswith('.txt'):b=b.replace(b'R8',b'R9')
  elif n.endswith('.xlsx'):
   buf=io.BytesIO()
   with zipfile.ZipFile(io.BytesIO(b))as oldbook,zipfile.ZipFile(buf,'w',8) as ob:
    for key in oldbook.namelist():
     x=oldbook.read(key)
     if key.endswith('.xml'):
      for a,c in [('痰液','深咳痰'),('深咳深咳痰','深咳痰'),('&#30192;&#28082;','深咳痰'),('合并1种基础疾病','1种基础疾病')]:
       x=x.replace(a.encode(),c.encode())
     ob.writestr(key,x)
   b=buf.getvalue()
   print(n, [x for x in openpyxl.load_workbook(io.BytesIO(b),read_only=True).sheetnames if 'S37c'in x])
  out.writestr(n,b)
with zipfile.ZipFile('tabs9.zip')as z:assert not z.testzip()
print('Table verified')
