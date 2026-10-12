#!/usr/bin/env python3
"""Sample rows and verify that newly received r squared equals prior r2."""
import argparse,csv,zipfile
from pathlib import Path
import numpy as np
BREEDS=("Duroc","Landrace","Yorkshire","Pietrain")
def breed(n):
    l=n.lower()
    for b in BREEDS[:3]:
        if b.lower() in l:return b
    return "Pietrain" if "train" in l else None
ap=argparse.ArgumentParser();ap.add_argument('--signed-zip',type=Path,required=True);ap.add_argument('--r2-zip',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();ans=[]
with zipfile.ZipFile(a.signed_zip) as rz,zipfile.ZipFile(a.r2_zip) as qz:
  rn=[x.filename for x in rz.infolist()];qn=[x.filename for x in qz.infolist()]
  for b in BREEDS:
    rm=next(x for x in rn if breed(x)==b and x.endswith('.vcor1'));rv=next(x for x in rn if breed(x)==b and x.endswith('.vcor1.vars'));qm=next(x for x in qn if breed(x)==b and x.endswith('.vcor2'))
    with rz.open(rv) as fh:n=sum(1 for x in fh if x.strip())
    take={0,1,n//4,n//2,(3*n)//4,n-2,n-1};errors=[];cells=0
    with rz.open(rm) as rf,qz.open(qm) as qf:
      for i,(rl,ql) in enumerate(zip(rf,qf)):
        if i not in take:continue
        r=np.fromstring(rl.decode(),sep='\t');q=np.fromstring(ql.decode(),sep='\t')
        if len(r)!=n or len(q)!=n:raise RuntimeError(f'{b}: sampled row length mismatch')
        errors.append(np.abs(r*r-q));cells+=n
    e=np.concatenate(errors);ans.append({'cohort':b,'sampled_rows':len(take),'sampled_cells':cells,'median_abs_r2_error':float(np.median(e)),'p99_abs_r2_error':float(np.quantile(e,.99)),'max_abs_r2_error':float(np.max(e)),'status':'PASS' if np.max(e)<2e-5 else 'FAIL'})
a.out.parent.mkdir(parents=True,exist_ok=True)
with a.out.open('w',newline='') as fh:w=csv.DictWriter(fh,fieldnames=ans[0].keys(),delimiter='\t');w.writeheader();w.writerows(ans)
for x in ans:print(x)
