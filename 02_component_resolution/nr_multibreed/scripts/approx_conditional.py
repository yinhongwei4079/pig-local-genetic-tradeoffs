#!/usr/bin/env python3
"""Approximate summary conditional tests from z scores and signed LD."""
import argparse,math
from pathlib import Path
import numpy as np,pandas as pd
ap=argparse.ArgumentParser();ap.add_argument('--npz',type=Path,required=True);ap.add_argument('--condition-bp',type=int,nargs='+',required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();x=np.load(a.npz,allow_pickle=True);R=x['R'].astype(float);z=x['z'].astype(float);bp=x['bp'].astype(int);ids=x['variant_ID'].astype(str)
c=np.array([np.where(bp==v)[0][0] for v in a.condition_bp],dtype=int);inv=np.linalg.pinv(R[np.ix_(c,c)]);ric=R[:,c];num=z-ric@inv@z[c];den2=1-np.einsum('ij,jk,ik->i',ric,inv,ric);den=np.sqrt(np.maximum(den2,1e-12));zc=num/den;p=np.array([math.erfc(abs(v)/math.sqrt(2)) for v in zc]);out=pd.DataFrame({'variant_ID':ids,'BP':bp,'z_marginal':z,'z_conditional':zc,'p_conditional':p});a.out.parent.mkdir(parents=True,exist_ok=True);out.to_csv(a.out,sep='\t',index=False);print(f'APPROX_CONDITIONAL={a.out} conditioned={a.condition_bp}')
