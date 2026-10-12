#!/usr/bin/env python3
import os
from pathlib import Path
import pandas as pd
from v20lib import read_table, write_table

def pick(cols,*names):
    lut={str(c).upper():c for c in cols}
    for n in names:
        if n.upper() in lut:return lut[n.upper()]
    raise RuntimeError(f'Missing required column; tried={names}; observed={list(cols)}')

def main():
    root=Path(os.environ['ANALYSIS_ROOT']); code=Path(os.environ['CODE_ROOT'])
    outdir=root/'work/cojo'; outdir.mkdir(parents=True,exist_ok=True)
    d=read_table(os.environ['LAND_SUMSTATS']); loci=read_table(code/'config/frozen_bft_loci.tsv')
    snp=pick(d.columns,'SNP','ID'); a1=pick(d.columns,'A1'); a2=pick(d.columns,'A2')
    freq=pick(d.columns,'AF1','FREQ','EAF'); beta=pick(d.columns,'BETA','B')
    se=pick(d.columns,'SE'); p=pick(d.columns,'P','PVAL'); n=pick(d.columns,'N')
    if 'locus' not in d: raise RuntimeError('LAND_SUMSTATS must contain locus')
    manifest=[]
    for _,l in loci.iterrows():
        x=d[d.locus.astype(str)==str(l.locus)][[snp,a1,a2,freq,beta,se,p,n]].copy()
        x.columns=['SNP','A1','A2','freq','b','se','p','N']
        for c in ['freq','b','se','p','N']:x[c]=pd.to_numeric(x[c],errors='coerce')
        x=x.dropna().drop_duplicates('SNP')
        x=x[(x.freq>0)&(x.freq<1)&(x.se>0)&(x.p>0)&(x.p<=1)&(x.N>0)]
        out=outdir/f'{l.locus}.ma'; write_table(x,out)
        manifest.append({'locus':l.locus,'ma_file':str(out),'n_variants':len(x),'status':'PASS' if len(x)>=100 else 'BLOCKED_TOO_FEW_VARIANTS'})
    m=pd.DataFrame(manifest); write_table(m,root/'results/qc/cojo_input_manifest.tsv')
    if (m.status!='PASS').any(): raise RuntimeError('At least one COJO locus has fewer than 100 valid variants')
    print(m.to_string(index=False)); print('COJO_INPUTS_COMPLETE='+str(outdir))

if __name__=='__main__':main()
