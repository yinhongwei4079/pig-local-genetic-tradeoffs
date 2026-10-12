#!/usr/bin/env python3
import argparse, csv, json
from pathlib import Path
import pandas as pd


def read(path):
    path=Path(path)
    if not path.is_file() or path.stat().st_size==0:
        return pd.DataFrame()
    try:return pd.read_csv(path,sep="\t")
    except pd.errors.EmptyDataError:return pd.DataFrame()


def truth(series):
    return series.astype(str).str.lower().isin(["true","1","yes"])


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--result-dir",type=Path,required=True);ap.add_argument("--work-dir",type=Path,required=True);a=ap.parse_args()
    tab=a.result_dir/"tables";qc=a.result_dir/"qc";report=a.result_dir/"report";tab.mkdir(parents=True,exist_ok=True);report.mkdir(parents=True,exist_ok=True)
    eq=read(tab/"ST_V23_03_full_eQTL_coloc.tsv");sq=read(tab/"ST_V23_04_full_sQTL_coloc.tsv");sp=read(tab/"ST_V23_06_v22_sparse_sensitivity.tsv")
    frames=[]
    for x in (eq,sq):
        if len(x):frames.append(x)
    allx=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    primary=allx[pd.to_numeric(allx.get("p12"),errors="coerce").eq(1e-5)].copy() if len(allx) else pd.DataFrame()
    if len(primary):
        primary["strong_final_bool"]=truth(primary["strong_final"])
        primary["evidence_level"]="No strong colocalisation"
        primary.loc[(primary["PP.H4"]>=.5),"evidence_level"]="Supportive"
        primary.loc[primary["strong_final_bool"],"evidence_level"]="Strong full-summary colocalisation"
        primary["mechanism_key"]=primary[["locus","trait","qtl_type","tissue","phenotype_id"]].astype(str).agg("|".join,axis=1)
        keep=["mechanism_key","locus","trait","qtl_type","tissue","phenotype_id","gene_id","gene_symbol","candidate_class","n_shared","min_molqtl_p","molqtl_q","PP.H3","PP.H4","H4_over_H3H4","evidence_level","status"]
        ledger=primary[keep].sort_values(["locus","candidate_class","PP.H4"],ascending=[True,True,False])
    else:
        ledger=pd.DataFrame(columns=["mechanism_key","locus","trait","qtl_type","tissue","phenotype_id","gene_id","gene_symbol","candidate_class","n_shared","min_molqtl_p","molqtl_q","PP.H3","PP.H4","H4_over_H3H4","evidence_level","status"])
    ledger.to_csv(tab/"ST_V23_07_mechanism_ledger.tsv",sep="\t",index=False)

    audit=read(qc/"ST_V23_01_input_audit.tsv")
    e_inputs=int(((audit.get("resource",pd.Series(dtype=str)).astype(str).str.startswith("eQTL_"))&(audit.get("status",pd.Series(dtype=str))=="PASS")).sum()) if len(audit) else 0
    s_inputs=int(((audit.get("resource",pd.Series(dtype=str)).astype(str).str.startswith("sQTL_"))&(audit.get("status",pd.Series(dtype=str))=="PASS")).sum()) if len(audit) else 0
    e_primary=primary[primary["qtl_type"]=="eQTL"] if len(primary) else pd.DataFrame()
    s_primary=primary[primary["qtl_type"]=="sQTL"] if len(primary) else pd.DataFrame()
    strong_e=int(truth(e_primary["strong_final"]).sum()) if len(e_primary) else 0
    strong_s=int(truth(s_primary["strong_final"]).sum()) if len(s_primary) else 0
    pre_e=int((truth(e_primary["strong_final"])&(e_primary["candidate_class"]=="PREREGISTERED")).sum()) if len(e_primary) else 0
    pre_s=int((truth(s_primary["strong_final"])&(s_primary["candidate_class"]=="PREREGISTERED")).sum()) if len(s_primary) else 0
    if pre_e and pre_s:tier="Tier A: convergent full eQTL and sQTL support"
    elif pre_e:tier="Tier B: full eQTL support; splicing convergence pending"
    elif strong_e:tier="Tier C: regional full eQTL support without preregistered-gene convergence"
    else:tier="Tier D: no strong full-eQTL colocalisation"
    gates=[
      ("three_full_eQTL_files","PASS" if e_inputs==3 else "FAIL",str(e_inputs)),
      ("full_eQTL_coloc_completed","PASS" if len(e_primary)>0 else "FAIL",str(len(e_primary))),
      ("allele_and_frequency_audit","PASS" if len(e_primary) and (e_primary["n_shared"]>=100).any() else "FAIL","minimum 100 shared variants"),
      ("three_prior_sensitivity","PASS" if len(eq) and eq.groupby(["locus","trait","tissue","phenotype_id"])["p12"].nunique().max()>=3 else "FAIL","p12=1e-6,1e-5,1e-4"),
      ("full_sQTL_coverage","PASS" if s_inputs==3 else "PARTIAL","%d/3 tissues"%s_inputs),
      ("v22_sparse_sensitivity","PASS" if len(sp)>0 else "NOT_RUN","sparse sensitivity only"),
      ("preregistered_full_eQTL_mechanism","PASS" if pre_e else "NO_STRONG_SIGNAL",str(pre_e)),
      ("preregistered_full_sQTL_mechanism","PASS" if pre_s else "PENDING_OR_NO_STRONG_SIGNAL",str(pre_s)),
    ]
    gate=pd.DataFrame(gates,columns=["gate","status","detail"]);gate.to_csv(tab/"ST_V23_08_final_gates.tsv",sep="\t",index=False)
    summary={"eQTL_primary_tests":len(e_primary),"sQTL_primary_tests":len(s_primary),"strong_eQTL":strong_e,"strong_sQTL":strong_s,
             "preregistered_strong_eQTL":pre_e,"preregistered_strong_sQTL":pre_s,"mechanism_tier":tier}
    (report/"v23_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    md=f"""# Project1 v23 full PigGTEx molecular-QTL integration

## Methods

Full cis-eQTL summary statistics from PigGTEx adipose, liver and muscle were analysed at the five loci frozen before v23. Full cis-sQTL statistics were included only when exact file size and MD5 gates passed. Molecular variants were harmonised to the Sscrofa11.1 GWAS summaries by chromosome, position and allele pair; strand-consistent non-ambiguous matches were retained and GWAS effects were flipped when required. Variant pairs with an absolute minor-allele-frequency difference above 0.20 were excluded. Colocalisation used full regional association statistics and coloc.abf with p1=p2=1e-4 and p12 values of 1e-6, 1e-5 and 1e-4. The prespecified primary prior was p12=1e-5. Strong support required PP.H4 at least 0.80 and PP.H4/(PP.H3+PP.H4) at least 0.80. Preregistered genes were separated from regional discovery genes; the latter additionally required a within-locus/tissue molecular-QTL FDR no greater than 0.05. The 439-pig skeletal summaries were evaluated only as a sparse-marker sensitivity analysis and were not used for high-resolution fine-mapping.

## Results

The primary analysis evaluated {len(e_primary)} trait–gene–tissue full-eQTL comparisons and {len(s_primary)} full-sQTL comparisons. Strong full-summary colocalisation was observed for {strong_e} eQTL comparisons and {strong_s} sQTL comparisons. Of these, {pre_e} eQTL and {pre_s} sQTL comparisons involved genes fixed before v23. The resulting molecular-mechanism classification was **{tier}**. Complete numerical results, prior sensitivity estimates, allele-audit counts and lead shared variants are provided in the supplementary workbook. Any sparse 439-pig result is described as independent regional sensitivity rather than molecular fine-mapping.

## Interpretation boundary

Full-summary coloc.abf assumes one causal signal per analysed trait in a region. Results are not described as multi-causal colocalisation unless the optional tissue-matched signed-LD SuSiE analysis is completed. A strong eQTL or sQTL supports a shared regulatory component; it does not by itself establish mediation from expression or splicing to carcass phenotype.
"""
    (report/"Project1_v23_methods_results.md").write_text(md,encoding="utf-8")
    print(f"V23_INTEGRATION_COMPLETE tier={tier} strong_eQTL={strong_e} strong_sQTL={strong_s}")


if __name__=="__main__":main()

