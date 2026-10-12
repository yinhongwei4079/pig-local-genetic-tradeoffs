#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd

def main():
    p=argparse.ArgumentParser(); p.add_argument('--phenotype',required=True); p.add_argument('--fam',required=True); p.add_argument('--out-prefix',required=True); a=p.parse_args()
    ph=pd.read_csv(a.phenotype); fam=pd.read_csv(a.fam,sep=r'\s+',header=None,names=['FID','IID','PAT','MAT','SEX','PHENO'])
    idcol='ID-PIG' if 'ID-PIG' in ph else ph.columns[0]; ph[idcol]=ph[idcol].astype(str); fam.IID=fam.IID.astype(str)
    d=fam[['FID','IID']].merge(ph,left_on='IID',right_on=idcol,how='inner')
    if 'BFT' not in d: raise RuntimeError('BFT phenotype column missing')
    prefix=Path(a.out_prefix); prefix.parent.mkdir(parents=True,exist_ok=True)
    d[['FID','IID','BFT']].dropna().to_csv(str(prefix)+'.pheno.tsv',sep='\t',index=False,header=False)
    cov=[c for c in ['season','breed','gender'] if c in d]
    X=pd.get_dummies(d[cov].astype(str),drop_first=True,dtype=int) if cov else pd.DataFrame(index=d.index)
    pd.concat([d[['FID','IID']],X],axis=1).to_csv(str(prefix)+'.covar.tsv',sep='\t',index=False,header=False)
    print(f'LANDRACE_PHENO_COMPLETE matched={len(d)} covariates={X.shape[1]}')
if __name__=='__main__': main()

