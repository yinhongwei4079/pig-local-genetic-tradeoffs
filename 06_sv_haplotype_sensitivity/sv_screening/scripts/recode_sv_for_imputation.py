#!/usr/bin/env python3
"""Encode candidate symbolic SV alleles as biallelic A/C markers for Beagle.

The original stable SV ID and coordinate are retained; dosage meaning is ALT-copy
count.  This avoids treating symbolic alleles as sequence variants and is safe
because candidate SVs are absent from the target SNP panel.
"""
from __future__ import annotations
import argparse, gzip, sys
from pathlib import Path


def main():
    p=argparse.ArgumentParser(); p.add_argument("--input",type=Path,required=True); p.add_argument("--ids",type=Path,required=True); a=p.parse_args()
    keep={x.strip() for x in a.ids.read_text().splitlines() if x.strip()}
    seen_pos=set(); n=0
    opener=gzip.open if a.input.suffix==".gz" else open
    with opener(a.input,"rt") as h:
        for line in h:
            if line.startswith("##"):
                sys.stdout.write(line); continue
            if line.startswith("#CHROM"):
                sys.stdout.write('##INFO=<ID=ORIG_ALLELES,Number=1,Type=String,Description="Original REF>ALT before A/C encoding">\n'); sys.stdout.write(line); continue
            f=line.rstrip().split("\t")
            if f[2] not in keep: continue
            key=(f[0],f[1])
            if key in seen_pos: raise RuntimeError(f"multiple candidate SVs at the same position: {key}")
            seen_pos.add(key); original=(f[3]+">"+f[4]).replace(";","_").replace(",","_")[:100]
            f[3],f[4]="A","C"; f[7]=(f[7]+";" if f[7] not in {".",""} else "")+"ORIG_ALLELES="+original
            sys.stdout.write("\t".join(f)+"\n"); n+=1
    if n==0: raise RuntimeError("no requested candidate SV was present")
if __name__=="__main__": main()
