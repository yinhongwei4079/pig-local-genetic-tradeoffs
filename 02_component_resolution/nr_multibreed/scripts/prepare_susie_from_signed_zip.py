#!/usr/bin/env python3
"""Build a compact SuSiE input directly from received text vcor1 ZIP.

The received GWAS effect allele is the minor allele (EAF <= 0.5), while PLINK2
default signed r is major-allele based. corr(2-X, 2-Y) == corr(X, Y), so the
matrix is on the same sign scale as minor-allele z scores. Near-ties are removed.
"""
import argparse,zipfile
from pathlib import Path
import numpy as np,pandas as pd
BREEDS=("Duroc","Landrace","Yorkshire","Pietrain")
def breed(n):
    l=n.lower()
    for b in BREEDS[:3]:
        if b.lower() in l:return b
    return "Pietrain" if "train" in l else None
ap=argparse.ArgumentParser();ap.add_argument('--signed-zip',type=Path,required=True);ap.add_argument('--sumstats',type=Path,required=True);ap.add_argument('--breed',choices=BREEDS,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--from-bp',type=int,default=96500000);ap.add_argument('--to-bp',type=int,default=98600000);ap.add_argument('--max-effect-eaf',type=float,default=.499);a=ap.parse_args()
ss=pd.read_csv(a.sumstats,sep='\t');needed={'variant_ID','BP','BETA','SE','effect_allele','other_allele','effect_allele_frequency','sample_size'}
if not needed.issubset(ss):raise RuntimeError(f'summary missing {needed-set(ss.columns)}')
if (ss.effect_allele_frequency>.500001).any():raise RuntimeError('effect allele is not consistently minor; allele orientation cannot be inferred without REF/ALT')
with zipfile.ZipFile(a.signed_zip) as zf:
    names=[x.filename for x in zf.infolist()];vm=next(x for x in names if breed(x)==a.breed and x.endswith('.vcor1.vars'));mm=next(x for x in names if breed(x)==a.breed and x.endswith('.vcor1'))
    with zf.open(vm) as fh:ids=[x.decode().strip() for x in fh if x.strip()]
    if ids!=ss.variant_ID.astype(str).tolist():raise RuntimeError('signed LD .vars and summary order differ')
    keep=ss.BP.between(a.from_bp,a.to_bp)&(ss.effect_allele_frequency<a.max_effect_eaf);ix=np.where(keep.to_numpy())[0];m=len(ix)
    if m<100:raise RuntimeError(f'too few retained variants: {m}')
    take=np.zeros(len(ids),dtype=bool);take[ix]=True;R=np.empty((m,m),dtype='<f4');out_i=0
    with zf.open(mm) as fh:
        for i,line in enumerate(fh):
            if not take[i]:continue
            row=np.fromstring(line.decode(),sep='\t',dtype=float)
            if len(row)!=len(ids):raise RuntimeError(f'row {i} has {len(row)} columns, expected {len(ids)}')
            R[out_i,:]=row[ix];out_i+=1
    if out_i!=m:raise RuntimeError('truncated signed LD matrix')
x=ss.loc[keep].copy();x['z_ld']=x.BETA/x.SE;diag=np.diag(R);asym=float(np.max(np.abs(R-R.T)))
if float(np.max(np.abs(diag-1)))>1e-4 or asym>2e-4:raise RuntimeError('signed LD diagonal/symmetry gate failed')
a.out.parent.mkdir(parents=True,exist_ok=True);R.tofile(a.out.with_suffix('.R.f32.bin'));x.to_csv(a.out.with_suffix('.variants.tsv'),sep='\t',index=False);a.out.with_suffix('.N.txt').write_text(str(int(x.sample_size.iloc[0]))+'\n');np.savez_compressed(a.out.with_suffix('.npz'),R=R,z=x.z_ld.to_numpy(float),n=np.array([int(x.sample_size.iloc[0])]),variant_ID=x.variant_ID.to_numpy(dtype=str),bp=x.BP.to_numpy(int),effect_allele=x.effect_allele.to_numpy(dtype=str),other_allele=x.other_allele.to_numpy(dtype=str))
pd.DataFrame([{'breed':a.breed,'input_variants':len(ss),'retained_variants':m,'excluded_near_half_frequency':int((ss.BP.between(a.from_bp,a.to_bp)&(ss.effect_allele_frequency>=a.max_effect_eaf)).sum()),'max_diag_error':float(np.max(np.abs(diag-1))),'max_asymmetry':asym,'orientation':'PLINK_default_major_r_equals_minor_effect_allele_r','status':'PASS'}]).to_csv(a.out.with_suffix('.qc.tsv'),sep='\t',index=False)
print(f'SUSIE_SIGNED_ZIP_INPUT={a.out} breed={a.breed} variants={m}')
