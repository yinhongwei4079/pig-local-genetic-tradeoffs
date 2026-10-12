#!/usr/bin/env python3
"""Validate a PLINK2 --r-unphased square bin4 ref-based matrix."""
import argparse,json
from pathlib import Path
import numpy as np
ap=argparse.ArgumentParser();ap.add_argument('--matrix',type=Path,required=True);ap.add_argument('--vars',type=Path,required=True);ap.add_argument('--pvar',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
ids=[x.strip() for x in a.vars.open() if x.strip()];n=len(ids);expected=n*n*4
if a.matrix.stat().st_size!=expected:raise RuntimeError(f'bin4 size mismatch: observed={a.matrix.stat().st_size} expected={expected}')
R=np.memmap(a.matrix,dtype='<f4',mode='r',shape=(n,n));rng=np.random.default_rng(20260924);idx=np.unique(np.r_[np.arange(min(n,100)),rng.integers(0,n,min(n,1000))]);diag=np.asarray(R[idx,idx]);sub=np.asarray(R[np.ix_(idx,idx)],dtype=float)
if not np.isfinite(sub).all():raise RuntimeError('non-finite signed LD values')
if np.max(np.abs(diag-1))>1e-3:raise RuntimeError('LD diagonal differs from 1')
if np.max(np.abs(sub-sub.T))>2e-4:raise RuntimeError('LD matrix is not symmetric')
if np.max(np.abs(sub))>1.0001:raise RuntimeError('LD outside [-1,1]')
header=''
with a.pvar.open(encoding='utf-8') as fh:
  for line in fh:
    if line.startswith('#CHROM'):header=line.strip().lstrip('#');break
if not header:raise RuntimeError('pvar with #CHROM header is required to document REF/ALT orientation')
a.out.parent.mkdir(parents=True,exist_ok=True);json.dump({'n_variants':n,'bytes':a.matrix.stat().st_size,'sampled_n':len(idx),'max_diag_error':float(np.max(np.abs(diag-1))),'max_sampled_asymmetry':float(np.max(np.abs(sub-sub.T))),'status':'PASS'},a.out.open('w'),indent=2)
print(f'SIGNED_LD_VALID=PASS n={n} out={a.out}')
