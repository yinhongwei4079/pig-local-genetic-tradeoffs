#!/usr/bin/env python3
"""Combine primary 1-Mb and candidate-only 0.5/2-Mb LAVA estimates."""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np,pandas as pd
def key(a,b):return "|".join(sorted((str(a),str(b))))
def main()->int:
    ap=argparse.ArgumentParser();ap.add_argument("--table1",required=True,type=Path);ap.add_argument("--map",action="append",required=True,type=Path);ap.add_argument("--bivar",action="append",required=True,type=Path);ap.add_argument("--out",required=True,type=Path);ap.add_argument("--audit",required=True,type=Path);a=ap.parse_args()
    if len(a.map)!=len(a.bivar):raise RuntimeError("--map and --bivar counts differ")
    t=pd.read_csv(a.table1,sep="\t");rows=[]
    for r in t.itertuples(index=False):rows.append(dict(candidate_locus=r.locus,phen1=r.phen1,phen2=r.phen2,window_bp=1_000_000,lava_locus=r.local_lava_locus,rho=r.local_rho,rho_lower=r.local_rho_lower,rho_upper=r.local_rho_upper,p=r.local_p,status="estimated",source="full_genome_primary"))
    for mp,bp in zip(a.map,a.bivar):
        m=pd.read_csv(mp,sep="\t");b=pd.read_csv(bp,sep="\t")
        for r in m.itertuples(index=False):
            if all(x in b.columns for x in ['locus','phen1','phen2']):
                pair_mask=pd.Series([key(x,y)==key(r.phen1,r.phen2) for x,y in zip(b.phen1,b.phen2)],index=b.index)
                z=b[(b.locus.astype(str)==str(r.sensitivity_locus))&pair_mask]
            else:z=pd.DataFrame()
            src="full_genome_existing" if "results/local" in str(bp.resolve()).replace("\\","/") else "candidate_subset"
            if z.empty:rows.append(dict(candidate_locus=r.candidate_locus,phen1=r.phen1,phen2=r.phen2,window_bp=r.window_bp,lava_locus=r.sensitivity_locus,status="not_estimable",source=src))
            else:
                x=z.sort_values('p').iloc[0];rows.append(dict(candidate_locus=r.candidate_locus,phen1=r.phen1,phen2=r.phen2,window_bp=r.window_bp,lava_locus=r.sensitivity_locus,rho=x.rho,rho_lower=x.get('rho.lower',np.nan),rho_upper=x.get('rho.upper',np.nan),p=x.p,status="estimated",source=src))
    out=pd.DataFrame(rows);out['direction']=np.where(out.rho>0,'synergistic',np.where(out.rho<0,'antagonistic','unresolved'))
    audit=out.groupby('candidate_locus').agg(n_windows=('status','size'),n_estimated=('status',lambda x:(x=='estimated').sum()),n_directions=('direction',lambda x:x[x!='unresolved'].nunique()),rho_min=('rho','min'),rho_max=('rho','max')).reset_index();audit['all_three_estimated']=audit.n_estimated.eq(3);audit['direction_concordant']=audit.n_directions.le(1)
    a.out.parent.mkdir(parents=True,exist_ok=True);out.to_csv(a.out,sep="\t",index=False);audit.to_csv(a.audit,sep="\t",index=False);print(audit.to_string(index=False));return 0
if __name__=="__main__":raise SystemExit(main())
