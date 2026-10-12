#!/usr/bin/env python3
"""Deduplicated, locus/trait/component-aware PigGTEx fine-map overlap."""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd

def norm(x: object)->str:return str(x).lower().removeprefix("chr").replace(":","_")
def main()->int:
    ap=argparse.ArgumentParser();ap.add_argument("--gwas-credible",required=True,type=Path);ap.add_argument("--piggtex-eqtl",required=True,type=Path);ap.add_argument("--piggtex-sqtl",required=True,type=Path);ap.add_argument("--out",required=True,type=Path);ap.add_argument("--min-pip",type=float,default=.01);a=ap.parse_args()
    g=pd.read_csv(a.gwas_credible,sep="\t");a.out.parent.mkdir(parents=True,exist_ok=True)
    if g.empty:g.to_csv(a.out,sep="\t",index=False);return 0
    g=g[["locus","trait","component","SNP","pip"]].drop_duplicates();g["variant_norm"]=g.SNP.map(norm);out=[]
    for qt,root in [("eQTL",a.piggtex_eqtl),("sQTL",a.piggtex_sqtl)]:
      for tissue in ("Muscle","Adipose","Liver","Hypothalamus"):
        p=root/f"{tissue}.susieinf.gz"
        if not p.is_file():raise FileNotFoundError(p)
        for q in pd.read_csv(p,sep="\t",compression="gzip",chunksize=500_000,usecols=lambda c:c in {"gene_id","variant_id","prob","cs","zval","post_mean"}):
          q["prob"]=pd.to_numeric(q.prob,errors="coerce").fillna(0);q["cs"]=pd.to_numeric(q.cs,errors="coerce")
          q=q[(q.prob>=a.min_pip)|(q.cs>=0)].drop_duplicates(["gene_id","variant_id","cs"])
          if q.empty:continue
          q["variant_norm"]=q.variant_id.map(norm);h=g.merge(q,on="variant_norm",how="inner",suffixes=("_gwas","_qtl"))
          if not h.empty:h["qtl_type"]=qt;h["tissue"]=tissue;out.append(h)
    z=pd.concat(out,ignore_index=True).drop_duplicates() if out else pd.DataFrame();z.to_csv(a.out,sep="\t",index=False);print(f"Deduplicated PigGTEx overlaps: {len(z)}");return 0
if __name__=="__main__":raise SystemExit(main())
