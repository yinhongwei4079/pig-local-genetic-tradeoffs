#!/usr/bin/env python3
import argparse, io, zipfile
from pathlib import Path
import pandas as pd
from v19lib import write_table

def main():
    p=argparse.ArgumentParser(); p.add_argument('--supplement-zip',required=True); p.add_argument('--locked-loci',required=True); p.add_argument('--out',required=True); a=p.parse_args()
    with zipfile.ZipFile(a.supplement_zip) as outer:
        member=next(x for x in outer.namelist() if x.endswith('s001.zip'))
        with zipfile.ZipFile(io.BytesIO(outer.read(member))) as inner:
            table=next(x for x in inner.namelist() if 'Table S1' in x and x.endswith('.xlsx'))
            d=pd.read_excel(io.BytesIO(inner.read(table)))
    loci=pd.read_csv(a.locked_loci,sep='\t'); rows=[]
    for _,r in loci.iterrows():
        x=d[(d.CHR.astype(str)==str(r.chr))&pd.to_numeric(d.POS,errors='coerce').between(r.start,r.end)].copy()
        if len(x): rows.append(x.assign(locus=r.locus,source='Wu_et_al_2026_threebreed_significant_only'))
    z=pd.concat(rows,ignore_index=True) if rows else pd.DataFrame(columns=list(d.columns)+['locus','source'])
    write_table(z,a.out)
    print(f'THREEBREED_SIGNIFICANT_OVERLAP rows={len(z)} interpretation=SIGNIFICANT_ONLY_NOT_FULL_REPLICATION')
if __name__=='__main__': main()

