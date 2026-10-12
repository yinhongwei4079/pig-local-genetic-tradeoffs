#!/usr/bin/env python3
from __future__ import annotations
import argparse, gzip
from pathlib import Path
import numpy as np


def first_number(value):
    try: return float(str(value).split(",")[0])
    except (TypeError, ValueError): return np.nan


def main():
    p=argparse.ArgumentParser(); p.add_argument("--vcf",type=Path,required=True); p.add_argument("--out",type=Path,required=True); a=p.parse_args()
    opener=gzip.open if str(a.vcf).endswith(".gz") else open
    n=0; a.out.parent.mkdir(parents=True,exist_ok=True)
    with opener(a.vcf,"rt") as src, a.out.open("w",encoding="utf-8",newline="\n") as out:
        for line in src:
            if line.startswith("#"): continue
            z=line.rstrip().split("\t")
            if len(z)<9: continue
            chrom,pos,vid,ref,alt=z[:5]
            if vid.startswith("pp_") or len(ref)!=1 or len(alt)!=1 or "," in alt: continue
            info=dict(x.split("=",1) if "=" in x else (x,"1") for x in z[7].split(";") if x)
            af=first_number(info.get("AF"))
            if not np.isfinite(af):
                ac,an=first_number(info.get("AC")),first_number(info.get("AN"))
                if np.isfinite(ac) and np.isfinite(an) and an>0: af=ac/an
            if not np.isfinite(af):
                fmt=z[8].split(":")
                if "GT" not in fmt: continue
                gi=fmt.index("GT"); ac=an=0
                for cell in z[9:]:
                    q=cell.split(":")
                    if gi>=len(q) or "." in q[gi]: continue
                    alleles=q[gi].replace("|","/").split("/")
                    try: ac+=sum(int(x) for x in alleles); an+=len(alleles)
                    except ValueError: pass
                if an==0: continue
                af=ac/an
            if 0<=af<=1:
                out.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t{af:.10g}\n"); n+=1
    if n<1000: raise RuntimeError(f"Only {n} usable SNP sites from {a.vcf}")
    print(f"REFERENCE_SITES_COMPLETE={a.out} n={n}")


if __name__=="__main__": main()

