#!/usr/bin/env python3
"""Build concise publication tables without modifying v10 results."""
from __future__ import annotations
import argparse,shutil
from pathlib import Path
import numpy as np,pandas as pd
def truth(x):return str(x).strip().lower() in {"true","1","t","yes"}
def read(p):return pd.read_csv(p,sep="\t")
def pair(a,b):return "|".join(sorted((str(a),str(b))))
def main():
    p=argparse.ArgumentParser();p.add_argument("--core",required=True,type=Path);p.add_argument("--hotfix-root",required=True,type=Path);p.add_argument("--v11-root",required=True,type=Path);a=p.parse_args()
    hf=a.hotfix_root/"results";res=a.v11_root/"results";td=res/"tables";td.mkdir(parents=True,exist_ok=True)
    core=read(a.core);old=read(hf/"tables/Table1_core_candidates.tsv");al=read(res/"component_alignment/component_alignment_summary.tsv")
    lava=read(res/"lava/core_lava_window_sensitivity.tsv");la=read(res/"lava/core_lava_window_audit.tsv").rename(columns={"candidate_locus":"locus"});q=read(res/"qtl/QTL22_locus_summary.tsv")
    qdetail=read(res/"qtl/QTL22_mechanism_ledger.tsv");qgenes=read(res/"qtl/QTL22_gene_priority.tsv")
    pb=read(hf/"replication/pigbiobank_locus_replication.tsv");pb["candidate_pair"]=""
    keep=[]
    for r in core.itertuples(index=False):
        z=pb[(pb.locus==r.locus)&(pb.primary_trait.isin([r.phen1,r.phen2]))].copy();z["candidate_pair"]=pair(r.phen1,r.phen2);keep.append(z)
    pbf=pd.concat(keep,ignore_index=True) if keep else pb.iloc[0:0]
    pbs=pbf.groupby("locus",as_index=False).agg(pigbiobank_pair_tests=("primary_trait","size"),pigbiobank_exact_sig_n=("mapping_relation",lambda x:0),pigbiobank_related_sig_n=("mapping_relation",lambda x:0))
    for i,r in pbs.iterrows():
        z=pbf[pbf.locus==r.locus];sig=pd.to_numeric(z.regional_bh_q,errors="coerce")<=.05
        pbs.loc[i,"pigbiobank_exact_sig_n"]=int((sig&(z.mapping_relation=="exact")).sum());pbs.loc[i,"pigbiobank_related_sig_n"]=int((sig&(z.mapping_relation!="exact")).sum())
    use=["locus","phen1","phen2","chr","start","stop","local_lava_locus","local_rho","local_rho_lower","local_rho_upper","local_p","local_q","local_direction","max_pp_h4","sensitivity_min_h4","classification","favourable_direction"]
    t=old[[x for x in use if x in old]].copy().merge(al,on=["locus","phen1","phen2"],how="left",suffixes=("","_align")).merge(la,on="locus",how="left").merge(q,on="locus",how="left").merge(pbs,on="locus",how="left")
    for c in ["qtl_mechanism_n","qtl_high_n","qtl_moderate_n","qtl_screen_only_n","pigbiobank_exact_sig_n","pigbiobank_related_sig_n"]:t[c]=pd.to_numeric(t.get(c,0),errors="coerce").fillna(0).astype(int)
    def tier(s):
        if s in {"same_shared_pair","same_shared_lead","credible_set_aligned"}:return "Tier 1 component-aligned cross-LD evidence"
        if s in {"nearby_shared_component_250kb","regional_shared_component_1mb"}:return "Tier 2 regional cross-LD evidence"
        if s=="different_subregion":return "Tier 3 shared region but different LD component"
        return "Tier 4 no Duroc shared-component support"
    t["evidence_tier"]=t.cross_ld_status.map(tier)
    t["article_role"]=np.where(t.local_direction.eq("antagonistic"),"lead antagonistic trade-off",np.where(t.evidence_tier.str.startswith("Tier 1"),"lead synergistic opportunity","supporting locus"))
    t["lava_window_result"]=np.where(t.all_three_estimated.map(truth)&t.direction_concordant.map(truth),"3-window direction stable",np.where(t.all_three_estimated.map(truth),"3-window direction discordant","incomplete window sensitivity"))
    t["f2_support_n"]=0
    rename={"max_pp_h4":"primary_region_max_h4","sensitivity_min_h4":"primary_parameter_min_h4","aligned_duroc_pp_h4":"duroc_aligned_h4","aligned_duroc_hit1":"duroc_aligned_hit1","aligned_duroc_hit2":"duroc_aligned_hit2","aligned_distance_trait1_bp":"distance_trait1_bp","aligned_distance_trait2_bp":"distance_trait2_bp","aligned_cs_jaccard_trait1":"cs_jaccard_trait1","aligned_cs_jaccard_trait2":"cs_jaccard_trait2"}
    t=t.rename(columns=rename)
    cols=["locus","phen1","phen2","chr","start","stop","local_rho","local_rho_lower","local_rho_upper","local_q","local_direction","primary_region_max_h4","primary_parameter_min_h4","primary_hit1","primary_hit2","duroc_region_max_h4","duroc_aligned_h4","duroc_aligned_hit1","duroc_aligned_hit2","distance_trait1_bp","distance_trait2_bp","cs_jaccard_trait1","cs_jaccard_trait2","cross_ld_status","lava_window_result","qtl_mechanism_n","qtl_high_n","qtl_moderate_n","pigbiobank_exact_sig_n","pigbiobank_related_sig_n","f2_support_n","evidence_tier","article_role"]
    t=t[[x for x in cols if x in t]].sort_values(["evidence_tier","local_q"])
    t.to_csv(td/"Table1_v11_core_evidence.tsv",sep="\t",index=False)
    lava.to_csv(td/"ST_V11_01_LAVA_window_sensitivity.tsv",sep="\t",index=False);la.to_csv(td/"ST_V11_02_LAVA_window_audit.tsv",sep="\t",index=False)
    al.to_csv(td/"ST_V11_03_component_alignment.tsv",sep="\t",index=False)
    read(res/"component_alignment/component_pair_matches.tsv").to_csv(td/"ST_V11_04_all_Duroc_shared_components.tsv",sep="\t",index=False)
    qdetail.to_csv(td/"ST_V11_05_QTL22_mechanism_ledger.tsv",sep="\t",index=False);qgenes.to_csv(td/"ST_V11_06_QTL_gene_priority.tsv",sep="\t",index=False)
    pbf.to_csv(td/"ST_V11_07_PigBiobank_candidate_pair_only.tsv",sep="\t",index=False)
    read(res/"component_alignment/duroc_credible_sets.tsv").to_csv(td/"ST_V11_08_Duroc_credible_sets.tsv",sep="\t",index=False)
    shutil.copy2(hf/"coloc/credible_sets.tsv",td/"ST_V11_09_primary_credible_sets.tsv")
    shutil.copy2(hf/"coloc/coloc_sensitivity.tsv",td/"ST_V11_10_primary_parameter_sensitivity.tsv")
    read(res/"qtl/QTL22_audit.tsv").to_csv(td/"ST_V11_11_QTL_audit.tsv",sep="\t",index=False)
    audit=pd.DataFrame([{"gate":"five_core_rows","status":"PASS" if len(t)==5 and t.locus.nunique()==5 else "FAIL","detail":len(t)},
      {"gate":"qtl22_rows","status":"PASS" if len(qdetail)==22 else "FAIL","detail":len(qdetail)},
      {"gate":"pair_specific_pigbiobank","status":"PASS" if all(pbf.apply(lambda r:r.primary_trait in set(core.loc[core.locus==r.locus,["phen1","phen2"]].iloc[0]),axis=1)) else "FAIL","detail":len(pbf)},
      {"gate":"f2_absent_not_imputed","status":"PASS","detail":"F2 support retained as zero; no evidence manufactured"}])
    audit.to_csv(td/"ST_V11_12_build_audit.tsv",sep="\t",index=False);print(t.to_string(index=False));return 0
if __name__=="__main__":raise SystemExit(main())
