#!/usr/bin/env python3
"""Create a one-row-per-screen QTL mechanism ledger for the 22 passing screens."""
from __future__ import annotations
import argparse,gzip,re
from pathlib import Path
import numpy as np,pandas as pd
GENE_RE=re.compile(r"ENSSSCG\d+")
def genes(x):return set(GENE_RE.findall(str(x)))
def read_gtf(path):
    if not path:return pd.DataFrame(columns=["gene_id","gene_name","gene_biotype"])
    op=gzip.open if str(path).endswith(".gz") else open;rows=[]
    with op(path,"rt",encoding="utf-8",errors="replace") as f:
        for line in f:
            if line.startswith("#"):continue
            q=line.rstrip("\n").split("\t")
            if len(q)<9 or q[2]!="gene":continue
            at=dict(re.findall(r'(\w+)\s+"([^"]+)"',q[8]));gid=at.get("gene_id","").split(".")[0]
            if gid:rows.append((gid,at.get("gene_name",gid),at.get("gene_biotype",at.get("gene_type",""))))
    return pd.DataFrame(rows,columns=["gene_id","gene_name","gene_biotype"]).drop_duplicates("gene_id")
def truth(x):return str(x).strip().lower() in {"true","1","t","yes"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--qtl-screen",required=True,type=Path);p.add_argument("--piggtex-overlap",required=True,type=Path);p.add_argument("--core",required=True,type=Path);p.add_argument("--gtf",type=Path);p.add_argument("--expected-count",type=int,default=22)
    for x in ["out-detail","out-summary","out-genes","out-audit"]:p.add_argument("--"+x,required=True,type=Path)
    a=p.parse_args();q=pd.read_csv(a.qtl_screen,sep="\t");ov=pd.read_csv(a.piggtex_overlap,sep="\t");core=pd.read_csv(a.core,sep="\t");ann=read_gtf(a.gtf)
    q=q[q.screen_pass.map(truth)].copy();q=q.sort_values(["locus","trait","tissue","qtl_type","phenotype_id"]).reset_index(drop=True)
    if len(q)!=a.expected_count:raise RuntimeError(f"Expected {a.expected_count} passing QTL screens, found {len(q)}")
    core_pair={r.locus:f"{r.phen1}|{r.phen2}" for r in core.itertuples(index=False)};out=[]
    for i,r in q.iterrows():
        z=ov[(ov.locus==r.locus)&(ov.trait==r.trait)&(ov.tissue==r.tissue)&(ov.qtl_type==r.qtl_type)].copy()
        exact=z[z.gene_id.astype(str)==str(r.phenotype_id)] if "gene_id" in z else z.iloc[0:0]
        if not exact.empty:hit=exact;mt="exact_event"
        else:
            gs=genes(r.phenotype_id);mask=z.gene_id.map(lambda x:bool(gs&genes(x))) if "gene_id" in z else pd.Series(False,index=z.index)
            hit=z[mask];mt="gene_token" if not hit.empty else "none"
        gid=next(iter(genes(r.phenotype_id)),str(r.phenotype_id))
        rec=dict(mechanism_id=f"QTL{i+1:02d}",locus=r.locus,candidate_pair=core_pair.get(r.locus,""),trait=r.trait,tissue=r.tissue,qtl_type=r.qtl_type,
          phenotype_id=r.phenotype_id,gene_id=gid,n_qtl_snps=r.n_snps,pp_h3=r.pp_h3,pp_h4=r.pp_h4,min_qtl_p=r.min_qtl_p,screen_method=r.screen_method,prior_p12=r.prior_p12,
          overlap_match_type=mt,n_finemap_overlap_rows=len(hit),n_finemap_overlap_variants=hit.SNP.nunique() if "SNP" in hit else 0,
          max_gwas_pip=pd.to_numeric(hit.pip,errors="coerce").max() if "pip" in hit else np.nan,
          max_qtl_prob=pd.to_numeric(hit.prob,errors="coerce").max() if "prob" in hit else np.nan,
          any_qtl_credible_set=bool((pd.to_numeric(hit.cs,errors="coerce")>=0).any()) if "cs" in hit else False)
        if not hit.empty and "pip" in hit:rec["top_overlap_variant"]=hit.assign(_x=pd.to_numeric(hit.pip,errors="coerce")).sort_values("_x",ascending=False).iloc[0].SNP
        else:rec["top_overlap_variant"]=""
        if rec["pp_h4"]>=.9 and rec["n_finemap_overlap_rows"]>0 and ((pd.notna(rec["max_qtl_prob"]) and rec["max_qtl_prob"]>=.1) or rec["any_qtl_credible_set"]):rec["mechanism_evidence"]="high"
        elif rec["pp_h4"]>=.8 and rec["n_finemap_overlap_rows"]>0:rec["mechanism_evidence"]="moderate"
        else:rec["mechanism_evidence"]="screen_only"
        out.append(rec)
    d=pd.DataFrame(out).merge(ann,on="gene_id",how="left");d["gene_name"]=d.gene_name.fillna(d.gene_id);d["gene_biotype"]=d.gene_biotype.fillna("")
    order={"high":3,"moderate":2,"screen_only":1};d["evidence_rank"]=d.mechanism_evidence.map(order)
    s=d.groupby(["locus","candidate_pair"],as_index=False).agg(qtl_mechanism_n=("mechanism_id","size"),qtl_high_n=("mechanism_evidence",lambda x:(x=="high").sum()),qtl_moderate_n=("mechanism_evidence",lambda x:(x=="moderate").sum()),qtl_screen_only_n=("mechanism_evidence",lambda x:(x=="screen_only").sum()),qtl_gene_n=("gene_id","nunique"),qtl_tissue_n=("tissue","nunique"),best_qtl_h4=("pp_h4","max"),finemap_supported_n=("n_finemap_overlap_rows",lambda x:(x>0).sum()))
    g=d.groupby(["locus","candidate_pair","gene_id","gene_name","gene_biotype"],as_index=False).agg(n_screens=("mechanism_id","size"),traits=("trait",lambda x:";".join(sorted(set(x)))),tissues=("tissue",lambda x:";".join(sorted(set(x)))),qtl_types=("qtl_type",lambda x:";".join(sorted(set(x)))),best_pp_h4=("pp_h4","max"),best_evidence_rank=("evidence_rank","max"),finemap_overlap_rows=("n_finemap_overlap_rows","sum"))
    g["best_evidence"]=g.best_evidence_rank.map({v:k for k,v in order.items()})
    audit=pd.DataFrame([{"gate":"passing_qtl_count","status":"PASS" if len(d)==a.expected_count else "FAIL","detail":len(d)},
      {"gate":"mechanism_id_unique","status":"PASS" if d.mechanism_id.is_unique else "FAIL","detail":d.mechanism_id.nunique()},
      {"gate":"five_candidate_coverage","status":"PASS" if d.locus.nunique()==4 and set(core.locus)-set(d.locus)=={"P1L0229"} else "REVIEW","detail":d.locus.nunique()},
      {"gate":"finite_h4","status":"PASS" if pd.to_numeric(d.pp_h4,errors="coerce").notna().all() else "FAIL","detail":pd.to_numeric(d.pp_h4,errors="coerce").notna().sum()}])
    for path,tab in [(a.out_detail,d),(a.out_summary,s),(a.out_genes,g),(a.out_audit,audit)]:path.parent.mkdir(parents=True,exist_ok=True);tab.to_csv(path,sep="\t",index=False)
    print(s.to_string(index=False));return 0
if __name__=="__main__":raise SystemExit(main())
