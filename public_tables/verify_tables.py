"""Check the twelve release worksheets in their original workbooks, without patient data.
Usage: python -B public_tables/verify_tables.py [--complete] PATH_TO_TABLES
Requires Python 3.11+ and openpyxl. No model fitting or figure generation.
"""
from pathlib import Path
from io import BytesIO
import csv, sys, hashlib
from openpyxl import load_workbook
def check(ok,context):
    if not ok: raise ValueError(context)
def run(root):
    with Path(__file__).with_name('release.tsv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    expected={}
    for row in rows:
        name=row['Workbook']
        check(expected.setdefault(name,row['SHA256'])==row['SHA256'],
              'Inconsistent workbook digests in release.tsv for '+name)
    check(len(rows)==12 and len(expected)==4,'Unexpected scope in release.tsv')
    problems=[]
    buffers={}
    for name,digest in expected.items():
        p=root/name
        try:
            data=p.read_bytes()
        except OSError as exc:
            problems.append(f'{name}: cannot read file ({exc.strerror})')
            continue
        actual=hashlib.sha256(data).hexdigest()
        if actual!=digest:
            problems.append(f'{name}: SHA-256 mismatch (expected {digest}, found {actual})')
        else:
            buffers[name]=data
    if problems:
        raise SystemExit('Workbook verification failed before worksheet checks.\n'
                         +'\n'.join(problems)
                         +'\nUse the unmodified public workbooks matching this software version. '
                          'Check the directory and release version. Do not edit release.tsv.')
    books={}; d={}; fields={}
    for r in rows:
        key=r['Worksheet'];book=r['Workbook']
        if book not in books:
            books[book]=load_workbook(BytesIO(buffers[book]),read_only=True,data_only=True)
        sh=books[book][key]
        it=iter(sh.values)
        header=next(it)
        fields[key]={v:i for i,v in enumerate(header)}
        check(' | '.join(header)==r['Fields'],key)
        d[key]=list(it)
        check(len(d[key])==int(r['Public rows']),key)
    check(len(d)==12 and len(books)==4,'scope')
    check([a[1] for a in d['S35a_Trajectories']]==[58,23,8,9],'S35a')
    check([sum(a[3] for a in d['S35b_Pairs'] if a[0]==visit and a[2]=='Composition') for visit in ('R1–R2','R2–R3','R1–R3')]==[112,101,104],'S35b')
    check(d['S36a_Self_comparisons'][0][1:2]==(23,) and d['S36a_Self_comparisons'][0][4]==19,'S36a')
    check(sorted([r[2:4] for r in d['S38a_Distances']])==[(96,86)]*2+[(98,88)]*2,'S38a')
    c=fields['S37d']
    check([sum(r[c[h]] for r in d['S37d']) for h in ['Events','Strict 3','All 4','Ratio','Gap','Coverage']]==[2517,345,21,1193,1435,1381] and sum(bool(r[c['Bidirectional pairs']]) for r in d['S37d'])==127,'S37d')
    check([sum(r[i] for r in d['S37g']) for i in (1,5,6)]==[36,2,0],'S37g')
    check([r[2]for r in d['S37j']]==[187,214,198,176,143,120,216,179,165],'Figure 4c')
    check(sum(r[2]for r in d['S20_Paired_detection'] if r[1]=='Both')==209,'S20')
    check([r[2] for r in d['S35_Sequences'] if r[1]=='Return'][:2]==[8,2],'S35')
    check(sum(r[2]for r in d['S37_Influence'] if r[1]=='Events')==171,'S37 influence')
    check([r[1]for r in d['S37_Patient_counts']]==[14,214,60,46,35,41,4,210,41,31],'S37 patient counts')
    check(sorted(r[1] for r in d['S40_Pairs'])==[160,206,208],'S40')
    for x in books.values():x.close()
    print('PASS 12 release worksheets in 4 books. This checks released statistics only.')
def check_supplement(root):
    """Check the full published supplement, including its index and TSV files."""
    with Path(__file__).with_name('supplement.sha256').open(encoding='utf-8') as f:
        rows = [line.rstrip().split('  ', 1) for line in f]
    names = {name for _, name in rows}
    check(len(rows) == len(names) == 41 and 'Table_index.xlsx' in names,
          'Invalid full supplement manifest')
    errors = []
    for digest, name in rows:
        path = root / name
        check(path.resolve().is_relative_to(root.resolve()), name)
        try:
            with path.open('rb') as source:
                actual = hashlib.file_digest(source, 'sha256').hexdigest()
            if actual != digest:
                errors.append(f'{name}: SHA-256 mismatch (expected {digest}, found {actual})')
        except OSError as exc:
            errors.append(f'{name}: cannot read file ({exc.strerror})')
    check(not errors, '\n'.join(errors))
    run(root)
    print('PASS 41 supplement files by SHA-256, including Table_index.xlsx. No model fitting.')

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--complete':
        check_supplement(Path(sys.argv[2]))
    elif len(sys.argv) == 2 and not sys.argv[1].startswith('--'):
        run(Path(sys.argv[1]))
    else:
        raise SystemExit('Usage: python -B public_tables/verify_tables.py [--complete] PATH_TO_TABLES')
