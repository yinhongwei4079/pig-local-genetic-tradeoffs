#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd


def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--result-dir",required=True); args=ap.parse_args()
    r=Path(args.result_dir); gates=[]
    def gate(name, ok, detail): gates.append({"gate":name,"status":"PASS" if ok else "FAIL","detail":detail})
    ev=pd.read_csv(r/"integrated/JASB_candidate_evidence.tsv",sep="\t")
    gate("five_core_loci",len(ev)==5 and ev.locus.nunique()==5,len(ev))
    p=ev[ev.locus=="P1L0229"]
    gate("FCR_RFI_not_falsely_replicated",len(p)==1 and str(p.iloc[0].duroc_replication).startswith("not_testable"),p.iloc[0].duroc_replication if len(p) else "missing")
    strong=ev[ev.duroc_replication=="strong_region_corrected_replication_lmm_direction_confirmed"]
    strong_ok=(strong.duroc_shared_p1_region_bonf.lt(.05) &
               strong.duroc_shared_p2_region_bonf.lt(.05) &
               strong.duroc_shared_lmm_direction_concordant.astype(str).str.lower().isin(["true","1"])).all()
    gate("strong_replication_definition",strong_ok,len(strong))
    dr=pd.read_csv(r/"duroc_replication/duroc_region_replication.tsv",sep="\t")
    gate("four_Duroc_testable",(dr.status=="TESTED").sum()==4,(dr.status=="TESTED").sum())
    sc=pd.read_csv(r/"single_cell/candidate_gene_celltype_expression.tsv",sep="\t")
    gate("single_cell_nonempty",len(sc)>0,len(sc))
    audit=pd.read_csv(r/"single_cell/cluster_annotation_audit.tsv",sep="\t")
    low_cells=audit.loc[audit.annotation_confidence=="low","n_cells"].sum()
    gate("single_cell_low_confidence_fraction",low_cells/audit.n_cells.sum()<=0.10,
         f"{low_cells}/{audit.n_cells.sum()}")
    sv=pd.read_csv(r/"sv/sv_workbook_audit.tsv",sep="\t")
    gate("SV_catalog_parsed",sv.usable.astype(str).str.lower().isin(["true","1"]).any(),sv.usable.sum())
    for f in ["Figure_J1_Duroc_candidate_region_association.pdf","Figure_J2_candidate_celltype_expression.pdf","Figure_J3_public_evidence_matrix.pdf"]:
        gate(f,(r/"figures/main"/f).is_file() and (r/"figures/main"/f).stat().st_size>1000,(r/"figures/main"/f).stat().st_size if (r/"figures/main"/f).exists() else 0)
    for f in ["Figure_SJ1_raw_vs_INT.pdf","Figure_SJ2_cell_annotation_audit.pdf"]:
        gate(f,(r/"figures/supplementary"/f).is_file() and (r/"figures/supplementary"/f).stat().st_size>1000,(r/"figures/supplementary"/f).stat().st_size if (r/"figures/supplementary"/f).exists() else 0)
    q=pd.DataFrame(gates); (r/"qc").mkdir(exist_ok=True); q.to_csv(r/"qc/JASB_v13_validation.tsv",sep="\t",index=False)
    print(q.to_string(index=False))
    if (q.status=="FAIL").any(): raise SystemExit("JASB v13 validation failed")
    print("JASB_V13_PIPELINE_COMPLETE")


if __name__=="__main__": main()
