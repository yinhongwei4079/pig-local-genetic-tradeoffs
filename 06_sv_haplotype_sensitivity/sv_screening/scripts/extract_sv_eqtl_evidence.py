#!/usr/bin/env python3
"""Rebuild candidate-locus SV-eQTL evidence directly from Nature Communications supplements."""
from __future__ import annotations
import argparse, re
from pathlib import Path
import pandas as pd

FILES={"MOESM7.xlsx":"liver","MOESM8.xlsx":"intramuscular_fat","MOESM9.xlsx":"longissimus_dorsi","MOESM10.xlsx":"backfat"}


def parse_esv(value):
    m=re.match(r"chr([^_]+)_(\d+)_(DEL|INS|DUP|INV)",str(value),re.I)
    return (m.group(1),int(m.group(2)),m.group(3).upper()) if m else (None,None,None)


def main():
    p=argparse.ArgumentParser(); p.add_argument("--input-dir",type=Path,required=True); p.add_argument("--loci",type=Path,required=True); p.add_argument("--out",type=Path,required=True); a=p.parse_args()
    loci=pd.read_csv(a.loci,sep="\t"); rows=[]
    for name,tissue in FILES.items():
        path=a.input_dir/name
        if not path.exists(): raise RuntimeError(f"Missing public supplement: {path}")
        x=pd.read_excel(path,header=1); x.columns=[str(c).strip() for c in x.columns]
        pcol=next(c for c in x if str(c).startswith("Pvalue")); hcol=next(c for c in x if "FINEMAP" in str(c))
        parsed=x.eSV.map(parse_esv); x["chr"]=[v[0] for v in parsed]; x["pos"]=[v[1] for v in parsed]; x["svtype"]=[v[2] for v in parsed]
        x["ensembl_gene"]=x.eGene.astype(str).str.extract(r"(ENSSSCG\d+)",expand=False)
        x["gene_symbol"]=x.eGene.astype(str).str.split("_").str[-1]
        x["p"]=pd.to_numeric(x[pcol],errors="coerce"); x["pph4"]=pd.to_numeric(x[hcol],errors="coerce")
        for loc in loci.itertuples():
            z=x[(x.chr.astype(str)==str(loc.chr)) & x.pos.between(loc.start,loc.stop)].copy()
            for r in z.itertuples():
                rows.append({"locus":loc.locus,"tissue":tissue,"eGene":r.eGene,"ensembl_gene":r.ensembl_gene,"gene_symbol":r.gene_symbol,
                             "sv_id":r.eSV,"chr":r.chr,"pos":r.pos,"svtype":r.svtype,"maf":getattr(r,"MAF"),"beta":getattr(r,"Beta"),"p":r.p,"pph4":r.pph4,
                             "high_confidence":bool(r.p<5e-8 and r.pph4>=.8)})
    out=pd.DataFrame(rows).sort_values(["locus","high_confidence","pph4","p"],ascending=[True,False,False,True])
    a.out.parent.mkdir(parents=True,exist_ok=True); out.to_csv(a.out,sep="\t",index=False)
    print(f"SV_EQTL_EVIDENCE={a.out} rows={len(out)} high={out.high_confidence.sum()}")
if __name__=="__main__": main()
