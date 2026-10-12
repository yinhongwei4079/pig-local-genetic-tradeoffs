#!/usr/bin/env python3
"""Select one fixed 0.5/2-Mb LAVA window that best overlaps each core 1-Mb signal."""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd

def key(a: object,b: object)->str:return "|".join(sorted((str(a),str(b))))
def main()->int:
    ap=argparse.ArgumentParser();ap.add_argument("--core",required=True,type=Path);ap.add_argument("--primary-bivar",required=True,type=Path);ap.add_argument("--full-loci",required=True,type=Path);ap.add_argument("--window",required=True,type=int);ap.add_argument("--out-loci",required=True,type=Path);ap.add_argument("--out-map",required=True,type=Path);a=ap.parse_args()
    core=pd.read_csv(a.core,sep="\t");one=pd.read_csv(a.primary_bivar,sep="\t");loci=pd.read_csv(a.full_loci,sep="\t")
    one["pair_key"]=[key(x,y) for x,y in zip(one.phen1,one.phen2)];rows=[]
    for r in core.itertuples(index=False):
        pk=key(r.phen1,r.phen2);z=one[(one.chr==r.chr)&(one.pair_key==pk)&(one.start<=r.stop)&(one.stop>=r.start)].copy()
        if z.empty:raise RuntimeError(f"No primary 1-Mb LAVA result for {r.locus} {pk}")
        z["overlap"]=z.apply(lambda x:max(0,min(int(x.stop),int(r.stop))-max(int(x.start),int(r.start))+1),axis=1);z=z.sort_values(["q","overlap"],ascending=[True,False]);p=z.iloc[0]
        w=loci[(loci.CHR==r.chr)&(loci.START<=p.stop)&(loci.STOP>=p.start)].copy()
        if w.empty:raise RuntimeError(f"No {a.window}-bp fixed window overlaps primary locus {p.locus}")
        w["overlap"]=w.apply(lambda x:max(0,min(int(x.STOP),int(p.stop))-max(int(x.START),int(p.start))+1),axis=1);mid=(int(p.start)+int(p.stop))/2;w["contains_mid"]=(w.START<=mid)&(w.STOP>=mid);w=w.sort_values(["overlap","contains_mid","START"],ascending=[False,False,True]);s=w.iloc[0]
        rows.append(dict(candidate_locus=r.locus,phen1=r.phen1,phen2=r.phen2,primary_locus=p.locus,primary_start=int(p.start),primary_stop=int(p.stop),window_bp=a.window,sensitivity_locus=s["LOC"],sensitivity_start=int(s["START"]),sensitivity_stop=int(s["STOP"]),overlap_bp=int(s["overlap"])))
    m=pd.DataFrame(rows);keep=loci[loci.LOC.isin(m.sensitivity_locus)].copy();a.out_loci.parent.mkdir(parents=True,exist_ok=True);keep.to_csv(a.out_loci,sep="\t",index=False);m.to_csv(a.out_map,sep="\t",index=False);print(f"Selected {len(keep)} unique {a.window}-bp windows for {len(m)} candidates");return 0
if __name__=="__main__":raise SystemExit(main())
