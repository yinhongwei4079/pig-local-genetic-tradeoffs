#!/usr/bin/env python3
import argparse
import pandas as pd
from v20lib import read_table,write_table

def main():
    p=argparse.ArgumentParser(); p.add_argument('--sumstats',required=True); p.add_argument('--locus',required=True)
    p.add_argument('--start',type=int,required=True); p.add_argument('--end',type=int,required=True)
    p.add_argument('--bim',required=True); p.add_argument('--out',required=True); p.add_argument('--ids',required=True); a=p.parse_args()
    d=read_table(a.sumstats); b=pd.read_csv(a.bim,sep=r'\s+',header=None,names=['CHR','SNP','CM','BP','BIM_A1','BIM_A2'])
    if 'POS' in d and 'BP' not in d:d=d.rename(columns={'POS':'BP'})
    x=d[(d.locus.astype(str)==a.locus)&pd.to_numeric(d.BP,errors='coerce').between(a.start,a.end)].copy()
    x=x.drop_duplicates('SNP'); m=b.merge(x,on='SNP',how='inner',validate='one_to_one')
    if len(m)!=len(b):
        missing=b.loc[~b.SNP.isin(m.SNP),'SNP'].head(20).tolist()
        raise RuntimeError(f'{a.locus}: {len(b)-len(m)} BIM variants lack summary statistics; examples={missing}')
    need=['SNP','CHR_y','BP_y','A1','A2','BETA','SE','P','N']
    if 'AF1' in m:need.append('AF1')
    miss=[c for c in need if c not in m]
    if miss:raise RuntimeError(f'{a.locus}: missing columns {miss}')
    out=m[need].rename(columns={'CHR_y':'CHR','BP_y':'BP'})
    write_table(out,a.out); pd.Series(out.SNP).to_csv(a.ids,index=False,header=False)
    print(f'FINEMAP_INPUT={a.locus} variants={len(out)}')
if __name__=='__main__':main()
