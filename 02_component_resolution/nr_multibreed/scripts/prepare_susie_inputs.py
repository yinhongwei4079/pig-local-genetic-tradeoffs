#!/usr/bin/env python3
"""Align NR effects to REF-dosage signed LD and create a compact SuSiE input."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
ap=argparse.ArgumentParser();ap.add_argument('--sumstats',type=Path,required=True);ap.add_argument('--matrix',type=Path,required=True);ap.add_argument('--vars',type=Path,required=True);ap.add_argument('--pvar',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--from-bp',type=int,default=96500000);ap.add_argument('--to-bp',type=int,default=98600000);a=ap.parse_args()
ids=pd.Series([x.strip() for x in a.vars.open() if x.strip()],name='variant_ID');nall=len(ids);pvar=pd.read_csv(a.pvar,sep='\t',comment=None);pvar.columns=[c.lstrip('#') for c in pvar.columns]
need={'ID','POS','REF','ALT'}
if not need.issubset(pvar.columns):raise RuntimeError(f'pvar lacks {need-set(pvar.columns)}')
pvar=pvar[['ID','POS','REF','ALT']].rename(columns={'ID':'variant_ID'})
if len(pvar)!=nall or not np.array_equal(ids.to_numpy(),pvar.variant_ID.astype(str).to_numpy()):raise RuntimeError('pvar and .vars order differ')
ss=pd.read_csv(a.sumstats,sep='\t');x=pvar.reset_index(names='ld_index').merge(ss,on='variant_ID',how='inner',validate='one_to_one');x=x[x.POS.between(a.from_bp,a.to_bp)].copy();direct=x.effect_allele.str.upper()==x.REF.str.upper();swap=x.effect_allele.str.upper()==x.ALT.str.upper();x=x[direct|swap].copy();direct=x.effect_allele.str.upper()==x.REF.str.upper();x['z_ref']=np.where(direct,x.BETA/x.SE,-x.BETA/x.SE)
ix=x.ld_index.to_numpy(int);Rall=np.memmap(a.matrix,dtype='<f4',mode='r',shape=(nall,nall));R=np.asarray(Rall[np.ix_(ix,ix)],dtype='<f4');a.out.parent.mkdir(parents=True,exist_ok=True);np.savez_compressed(a.out.with_suffix('.npz'),R=R,z=x.z_ref.to_numpy(float),n=np.array([int(x.sample_size.iloc[0])]),variant_ID=x.variant_ID.astype(str).to_numpy(),bp=x.POS.to_numpy(int),ref=x.REF.astype(str).to_numpy(),alt=x.ALT.astype(str).to_numpy());R.tofile(a.out.with_suffix('.R.f32.bin'))
x.to_csv(a.out.with_suffix('.variants.tsv'),sep='\t',index=False);a.out.with_suffix('.N.txt').write_text(str(int(x.sample_size.iloc[0]))+'\n');print(f'SUSIE_INPUT_PREFIX={a.out} variants={len(x)}')
