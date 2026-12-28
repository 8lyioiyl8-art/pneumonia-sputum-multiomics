from pathlib import Path
orig=Path('../P23_QC3_20261224_R1')
code=(orig/'P23_QC3_20261224_R1_check.py').read_text()
exec(code.split("with zipfile.ZipFile('audit.zip'")[0])
for f in ['cells.tsv','features.tsv','qc_excluded.tsv','detection_excluded.tsv','duplicates.tsv','logdiff.tsv','representatives_log.tsv']:
 print('check',f,sha(Path(f))==sha(orig/f))
 (Path('res')/('E_QC_'+f)).write_bytes(Path(f).read_bytes())
