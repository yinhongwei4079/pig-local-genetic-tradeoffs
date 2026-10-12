#!/usr/bin/env python3
"""Fail-fast scientific and file-integrity gates for the five-candidate rerun."""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd

def read(p:Path)->pd.DataFrame:
    if not p.is_file() or not p.stat().st_size:raise RuntimeError(f"Missing/empty required output: {p}")
    return pd.read_csv(p,sep="\t")
def main()->int:
    ap=argparse.ArgumentParser();ap.add_argument("--root",required=True,type=Path);ap.add_argument("--core",required=True,type=Path);a=ap.parse_args();r=a.root/"results";core=read(a.core)
    co=read(r/"coloc/coloc_summary.tsv");cs=read(r/"coloc/credible_sets.tsv");sens=read(r/"coloc/coloc_sensitivity.tsv");comp=read(r/"coloc/coloc_component_summary.tsv");qtl=read(r/"regulatory/qtl_coloc_screen.tsv");tab=read(r/"tables/Table1_core_candidates.tsv")
    expected=set(zip(core.locus,core.phen1,core.phen2));observed=set(zip(co.locus,co.phen1,co.phen2));missing=expected-observed
    if missing:raise RuntimeError(f"Core candidates missing from primary coloc: {sorted(missing)}")
    if cs.duplicated(["locus","trait","lambda","component","SNP"]).any():raise RuntimeError("Duplicate credible-set keys remain")
    component_key="component_pair" if "component_pair" in comp.columns else "component_index" if "component_index" in comp.columns else None
    if component_key is None:raise RuntimeError(f"Component summary has no component identifier; columns={list(comp.columns)}")
    if comp.duplicated(["locus","phen1","phen2","lambda","p12",component_key]).any():raise RuntimeError(f"Duplicate component keys remain ({component_key})")
    counts=sens.groupby(["locus","phen1","phen2"]).size()
    if (counts<4).any():raise RuntimeError(f"Incomplete sensitivity grid: {counts[counts<4].to_dict()}")
    forbidden={"q","fdr","bh_q"}&set(qtl.columns)
    if forbidden:raise RuntimeError(f"Invalid QTL posterior-derived q columns found: {sorted(forbidden)}")
    if len(tab)!=len(core):raise RuntimeError(f"Table 1 has {len(tab)} rows, expected {len(core)}")
    out=pd.DataFrame([{"gate":"five_core_present","status":"PASS","detail":len(expected)},
      {"gate":"credible_set_unique","status":"PASS","detail":len(cs)},
      {"gate":"component_pairs_unique","status":"PASS","detail":f"{len(comp)} rows; key={component_key}"},
      {"gate":"four_sensitivity_settings","status":"PASS","detail":len(sens)},
      {"gate":"qtl_no_invalid_q","status":"PASS","detail":len(qtl)},
      {"gate":"table1_five_rows","status":"PASS","detail":len(tab)}])
    out.to_csv(r/"hotfix_validation.tsv",sep="\t",index=False);print(out.to_string(index=False));return 0
if __name__=="__main__":raise SystemExit(main())
