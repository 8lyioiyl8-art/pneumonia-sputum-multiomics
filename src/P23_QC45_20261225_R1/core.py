from pathlib import Path
import sys,os
assert os.getenv('SLURM_JOB_ID')
prev=Path('../P23_QC3_20261224_R1')
svdir=Path('../P23_SV_20261225_R1')
exec((prev/'P23_QC3_20261224_R1_check.py').read_text().split("print('shapes'")[0])
def out(x,name):
 pd.DataFrame(x).to_csv('results/'+name+'.tsv',index=False,sep='\t',float_format='%.12g',na_rep='NA')
Path('results').mkdir(exist_ok=True)
