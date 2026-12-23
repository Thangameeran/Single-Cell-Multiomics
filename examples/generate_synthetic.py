"""Generate a deterministic, fictional count-table example; no real biological data."""
from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
rng=np.random.default_rng(42)
rna=[]; meta=[]; atac=[]
for i in range(8):
    sample=f'S{i+1:02d}'
    group='A' if i<4 else 'B'
    latent=(i%4)*.15+(i>=4)*.85
    rates=np.exp(np.linspace(-.6,.7,12)*latent+1.7)
    for j in range(30):
        cell=f'{sample}_C{j+1:03d}'
        rna.append([cell,*rng.poisson(rates)])
        meta.append([cell,sample,group])
    atac.append([sample,*rng.poisson(300*np.exp(np.linspace(-.8,.9,10)*latent))])
for filename,rows,columns in [
    ('synthetic_rna.csv',rna,['cell_id']+[f'gene_{j+1:02d}' for j in range(12)]),
    ('synthetic_metadata.csv',meta,['cell_id','sample_id','group']),
    ('synthetic_atac.csv',atac,['sample_id']+[f'peak_{j+1:02d}' for j in range(10)])]:
    pd.DataFrame(rows,columns=columns).to_csv(out/filename,index=False,lineterminator='\n')
