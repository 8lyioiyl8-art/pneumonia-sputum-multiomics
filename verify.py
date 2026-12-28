"""Check this distribution using only the standard library. No analysis code is imported."""
from pathlib import Path
from hashlib import sha256
import csv, argparse, warnings, ast, sys
base=Path(__file__).resolve().parent
def check(ok, why):
    if not ok:
        raise SystemExit('FAIL '+str(why))
def path(n):
    p=(base/n).resolve()
    check(p.is_relative_to(base), n)
    return p
def rows(n):
    with path('index/'+n+'.tsv').open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--figure',help='e.g. G04 or Figure_4')
    parser.add_argument('--table',help='e.g. S37 or 1')
    args=parser.parse_args()
    seen=set()
    for line in path('SHA256SUMS').read_text(encoding='utf-8').splitlines():
        h,n=line.split('  ',1)
        check(n not in seen and sha256(path(n).read_bytes()).hexdigest()==h,n)
        seen.add(n)
    files={r['path'] for r in rows('sources')}
    check(len(files)==len(rows('sources'))==266,'source count')
    check(files=={n for n in seen if n.startswith('src/')},'source index')
    check(files=={p.relative_to(base).as_posix()for p in path('src').rglob('*')if p.is_file()},'extra files in src')
    for r in rows('sources'):
        b=path(r['path']).read_bytes()
        check(str(len(b))==r['bytes'] and sha256(b).hexdigest()==r['sha256'],r['path'])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',SyntaxWarning)
        warnings.simplefilter('ignore',DeprecationWarning)
        for n in seen:
            if n.endswith('.py'):compile(path(n).read_bytes(),n,'exec')
    for target,num,field in [('figures',38,'figure_sources'),('tables',43,'related_sources'),('methods',4,'program'),('trace',82,'path')]:
        rr=rows(target)
        check(len(rr)==num, target)
        for r in rr:
            for loc in r[field].split(' | '):check(loc in files,loc)
    for target,value,cols in [('figures',args.figure,('key','asset')),('tables',args.table,('table',))]:
        if value:
            picks=[r for r in rows(target) if any(r[k].lower()==value.lower() for k in cols)]
            check(len(picks)==1,value)
            for k,v in picks[0].items():print(k,v,sep='\t')
    print('OK',len(seen),'checksums,',len(files),'source paths, 38 artwork records, 43 tables. No study code executed.')
if __name__=='__main__':run()
