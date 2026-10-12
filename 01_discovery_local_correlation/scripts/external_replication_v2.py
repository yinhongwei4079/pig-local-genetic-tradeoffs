#!/usr/bin/env python3
"""Trait-matched PigBiobank recurrence and locus/component-aware F2 support."""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def bh(p: pd.Series) -> pd.Series:
    x=pd.to_numeric(p,errors="coerce").to_numpy(float);out=np.full(len(x),np.nan);ok=np.isfinite(x)
    if not ok.any(): return pd.Series(out,index=p.index)
    idx=np.flatnonzero(ok);order=idx[np.argsort(x[idx])];ranked=x[order]*len(order)/np.arange(1,len(order)+1)
    ranked=np.minimum.accumulate(ranked[::-1])[::-1];out[order]=np.minimum(ranked,1);return pd.Series(out,index=p.index)

def norm_variant(x: object) -> str:
    s=str(x).lower().removeprefix("chr").replace(":","_")
    return s

def pigbiobank(root: Path,loci: pd.DataFrame,mapping: pd.DataFrame,clump_bp: int) -> pd.DataFrame:
    rows=[]
    for path in sorted(root.glob("*.txt.gz")):
        pt=path.name.removesuffix(".txt.gz");maps=mapping[mapping.pigbiobank_trait==pt]
        if maps.empty: continue
        state={r.locus:{"n":0,"p":np.inf,"pos":None} for r in loci.itertuples(index=False)}
        for chunk in pd.read_csv(path,sep="\t",chunksize=500_000,compression="gzip"):
            chunk["chromosome"]=pd.to_numeric(chunk["chromosome"],errors="coerce");chunk["position"]=pd.to_numeric(chunk["position"],errors="coerce");chunk["p_value"]=pd.to_numeric(chunk["p_value"],errors="coerce")
            for r in loci.itertuples(index=False):
                h=chunk[(chunk.chromosome==r.chr)&chunk.position.between(r.start,r.stop)&chunk.p_value.notna()]
                if h.empty: continue
                st=state[r.locus];st["n"]+=len(h);b=h.loc[h.p_value.idxmin()]
                if float(b.p_value)<st["p"]:st["p"]=float(b.p_value);st["pos"]=int(b.position)
        for m in maps.itertuples(index=False):
            for r in loci.itertuples(index=False):
                st=state[r.locus]
                if st["n"]: rows.append(dict(locus=r.locus,primary_trait=m.primary_trait,pigbiobank_trait=pt,mapping_relation=m.mapping_relation,
                    mapping_interpretation=m.interpretation,chr=int(r.chr),start=int(r.start),stop=int(r.stop),lead_position=st["pos"],min_p=st["p"],
                    n_variants=st["n"],regional_bonferroni_p=min(1.,st["p"]*st["n"]),direction_available=False))
    if not rows:return pd.DataFrame(columns=["locus","primary_trait","pigbiobank_trait","mapping_relation","chr","lead_position","min_p","n_variants","regional_bonferroni_p","regional_bh_q","distance_clump_lead"])
    z=pd.DataFrame(rows);z["regional_bh_q"]=bh(z.regional_bonferroni_p);z["distance_clump_lead"]=False
    for _,g in z.sort_values("min_p").groupby(["pigbiobank_trait","chr"],sort=False):
        chosen=[]
        for i,r in g.iterrows():
            if all(abs(int(r.lead_position)-p)>clump_bp for p in chosen):z.loc[i,"distance_clump_lead"]=True;chosen.append(int(r.lead_position))
    return z.sort_values(["regional_bh_q","min_p"])

def f2_support(f2dir: Path,cs: pd.DataFrame,effect_rule: str) -> pd.DataFrame:
    empty_cols=["locus","trait","component","SNP","pip","variant_norm","phenotype_id","variant_id","slope","slope_se","pval_nominal","qval","is_eGene","qtl_type","f2_effect_allele_rule","direction_evaluable","direction_note"]
    if cs.empty:return pd.DataFrame(columns=empty_cols)
    keys=[c for c in ["locus","trait","component","SNP","pip"] if c in cs];c=cs[keys].drop_duplicates().copy();c["variant_norm"]=c.SNP.map(norm_variant)
    out=[]
    for name,qt in [("F2.582id.cis-eqtl.fdr0.05.txt","eQTL"),("F2.582id.cis-sqtl.fdr0.05.txt","sQTL")]:
        p=f2dir/name
        if not p.is_file():raise FileNotFoundError(p)
        f=pd.read_csv(p,sep="\t");f["variant_norm"]=f.variant_id.map(norm_variant);h=c.merge(f,on="variant_norm",how="inner",suffixes=("_gwas","_f2"))
        if h.empty:continue
        h["qtl_type"]=qt;h["f2_effect_allele_rule"]=effect_rule;h["direction_evaluable"]=effect_rule=="ALT"
        h["direction_note"]=np.where(h.direction_evaluable,"F2 slope treated as ALT-allele effect; verify source metadata","not evaluated because the released F2 effect-allele convention was not assumed")
        out.append(h)
    return pd.concat(out,ignore_index=True) if out else pd.DataFrame(columns=empty_cols)

def main()->int:
    ap=argparse.ArgumentParser();ap.add_argument("--loci",required=True,type=Path);ap.add_argument("--trait-map",required=True,type=Path);ap.add_argument("--pigbiobank",required=True,type=Path)
    ap.add_argument("--credible",required=True,type=Path);ap.add_argument("--f2-dir",required=True,type=Path);ap.add_argument("--out-dir",required=True,type=Path)
    ap.add_argument("--clump-bp",type=int,default=1_000_000);ap.add_argument("--f2-effect-allele",choices=["UNKNOWN","ALT"],default="UNKNOWN");a=ap.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    loci=pd.read_csv(a.loci,sep="\t").drop_duplicates(["locus"]);mapping=pd.read_csv(a.trait_map,sep="\t")
    pigbiobank(a.pigbiobank,loci,mapping,a.clump_bp).to_csv(a.out_dir/"pigbiobank_locus_replication.tsv",sep="\t",index=False)
    cs=pd.read_csv(a.credible,sep="\t") if a.credible.exists() and a.credible.stat().st_size else pd.DataFrame()
    f2_support(a.f2_dir,cs,a.f2_effect_allele).to_csv(a.out_dir/"f2_credible_set_support.tsv",sep="\t",index=False)
    print(f"Corrected replication outputs written to {a.out_dir}");return 0
if __name__=="__main__":raise SystemExit(main())
