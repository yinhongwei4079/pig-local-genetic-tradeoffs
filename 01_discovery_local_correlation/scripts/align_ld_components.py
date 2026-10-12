#!/usr/bin/env python3
"""Align primary and Duroc SuSiE component pairs using lead positions and credible sets."""
from __future__ import annotations
import argparse,re
from pathlib import Path
import numpy as np,pandas as pd

def pos(s):
    m=re.match(r"(?:chr)?[^_]*_(\d+)_",str(s));return int(m.group(1)) if m else np.nan
def hcol(d,k):
    z=[x for x in d.columns if k in x];
    if not z: raise RuntimeError(f"Cannot find {k} column in {list(d.columns)}")
    return z[0]
def pair_key(a,b): return "|".join(sorted((str(a),str(b))))
def cs_set(d,locus,trait,component):
    if pd.isna(component): return set()
    z=d[(d.locus==locus)&(d.trait==trait)&(pd.to_numeric(d.component,errors="coerce")==float(component))]
    return set(z.SNP.dropna().astype(str))
def jac(a,b): return len(a&b)/len(a|b) if a|b else np.nan

def main():
    ap=argparse.ArgumentParser()
    for x in ["primary-components","primary-credible","duroc-components","duroc-credible","primary-summary","out-pairs","out-summary"]:ap.add_argument("--"+x,required=True,type=Path)
    a=ap.parse_args();pc=pd.read_csv(a.primary_components,sep="\t");pcred=pd.read_csv(a.primary_credible,sep="\t")
    dc=pd.read_csv(a.duroc_components,sep="\t");dcred=pd.read_csv(a.duroc_credible,sep="\t");ps=pd.read_csv(a.primary_summary,sep="\t")
    for d in (pc,dc):
        d["pair_key"]=[pair_key(x,y) for x,y in zip(d.phen1,d.phen2)]
        if "component_pair" not in d.columns:d["component_pair"]=[f"component_pair_{int(x):03d}" for x in d.component_index]
    ph4=hcol(pc,"PP.H4");dh4=hcol(dc,"PP.H4");dh3=hcol(dc,"PP.H3")
    if "lambda" in pc: pc=pc[np.isclose(pd.to_numeric(pc["lambda"]),.01)]
    if "p12" in pc: pc=pc[np.isclose(pd.to_numeric(pc.p12),1e-5)]
    rows=[];summ=[]
    for s in ps.itertuples(index=False):
        pk=pair_key(s.phen1,s.phen2);p=pc[(pc.locus==s.locus)&(pc.pair_key==pk)].copy()
        if p.empty: raise RuntimeError(f"No primary component row for {s.locus} {pk}")
        p[ph4]=pd.to_numeric(p[ph4],errors="coerce");pr=p.sort_values(ph4,ascending=False).iloc[0]
        # Primary v10 component table may not contain hit1/hit2: derive component leads from credible-set max PIP.
        def lead_from_cs(trait,component):
            z=pcred[(pcred.locus==s.locus)&(pcred.trait==trait)&(pd.to_numeric(pcred.component,errors="coerce")==float(component))].copy()
            if z.empty:return np.nan
            return z.sort_values("pip",ascending=False).iloc[0].SNP
        pidx1=pr.get("idx1",np.nan);pidx2=pr.get("idx2",np.nan)
        phit1=pr.get("hit1",lead_from_cs(s.phen1,pidx1));phit2=pr.get("hit2",lead_from_cs(s.phen2,pidx2))
        if pd.isna(phit1):phit1=lead_from_cs(s.phen1,pidx1)
        if pd.isna(phit2):phit2=lead_from_cs(s.phen2,pidx2)
        pset1=cs_set(pcred,s.locus,s.phen1,pidx1);pset2=cs_set(pcred,s.locus,s.phen2,pidx2)
        d=dc[(dc.locus==s.locus)&(dc.pair_key==pk)].copy();d[dh4]=pd.to_numeric(d[dh4],errors="coerce");d[dh3]=pd.to_numeric(d[dh3],errors="coerce")
        shared=d[d[dh4]>=.8].copy();region=d.sort_values(dh4,ascending=False).iloc[0] if not d.empty else None
        for _,q in shared.iterrows():
            ds1=cs_set(dcred,s.locus,s.phen1,q.idx1);ds2=cs_set(dcred,s.locus,s.phen2,q.idx2)
            d1=abs(pos(phit1)-pos(q.hit1));d2=abs(pos(phit2)-pos(q.hit2))
            rows.append(dict(locus=s.locus,phen1=s.phen1,phen2=s.phen2,primary_component_pair=pr.component_pair,
              primary_idx1=pidx1,primary_idx2=pidx2,primary_hit1=phit1,primary_hit2=phit2,primary_pp_h4=pr[ph4],
              duroc_component_pair=q.component_pair,duroc_idx1=q.idx1,duroc_idx2=q.idx2,duroc_hit1=q.hit1,duroc_hit2=q.hit2,
              duroc_pp_h4=q[dh4],duroc_pp_h3=q[dh3],distance_trait1_bp=d1,distance_trait2_bp=d2,
              max_distance_bp=np.nanmax([d1,d2]),mean_distance_bp=np.nanmean([d1,d2]),same_hit_count=int(str(phit1)==str(q.hit1))+int(str(phit2)==str(q.hit2)),
              cs_overlap_trait1=len(pset1&ds1),cs_overlap_trait2=len(pset2&ds2),cs_jaccard_trait1=jac(pset1,ds1),cs_jaccard_trait2=jac(pset2,ds2),
              primary_cs_size_trait1=len(pset1),primary_cs_size_trait2=len(pset2),duroc_cs_size_trait1=len(ds1),duroc_cs_size_trait2=len(ds2)))
        cand=pd.DataFrame([x for x in rows if x["locus"]==s.locus])
        if cand.empty:
            best=None;status="no_duroc_shared"
        else:
            rank=cand.copy();rank["both_overlap"]=((rank.cs_overlap_trait1>0)&(rank.cs_overlap_trait2>0)).astype(int)
            rank["jaccard_sum"]=rank[["cs_jaccard_trait1","cs_jaccard_trait2"]].fillna(0).sum(axis=1)
            best=rank.sort_values(["same_hit_count","both_overlap","jaccard_sum","max_distance_bp","duroc_pp_h4"],ascending=[False,False,False,True,False]).iloc[0]
            if best.same_hit_count==2:status="same_shared_pair"
            elif best.same_hit_count>=1:status="same_shared_lead"
            elif best.cs_overlap_trait1>0 and best.cs_overlap_trait2>0 and best.max_distance_bp<=250000:status="credible_set_aligned"
            elif best.max_distance_bp<=250000:status="nearby_shared_component_250kb"
            elif best.max_distance_bp<=1000000:status="regional_shared_component_1mb"
            else:status="different_subregion"
        base=dict(locus=s.locus,phen1=s.phen1,phen2=s.phen2,primary_component_pair=pr.component_pair,primary_pp_h4=pr[ph4],primary_hit1=phit1,primary_hit2=phit2,
          duroc_region_max_h4=np.nan if region is None else region[dh4],duroc_region_max_hit1=np.nan if region is None else region.hit1,duroc_region_max_hit2=np.nan if region is None else region.hit2,cross_ld_status=status)
        if best is not None:
            for k in ["duroc_component_pair","duroc_pp_h4","duroc_pp_h3","duroc_hit1","duroc_hit2","distance_trait1_bp","distance_trait2_bp","max_distance_bp","cs_overlap_trait1","cs_overlap_trait2","cs_jaccard_trait1","cs_jaccard_trait2","primary_cs_size_trait1","primary_cs_size_trait2","duroc_cs_size_trait1","duroc_cs_size_trait2"]:base["aligned_"+k]=best[k]
        summ.append(base)
    od=pd.DataFrame(rows);sd=pd.DataFrame(summ);a.out_pairs.parent.mkdir(parents=True,exist_ok=True)
    od.to_csv(a.out_pairs,sep="\t",index=False);sd.to_csv(a.out_summary,sep="\t",index=False)
    print(sd[["locus","cross_ld_status","primary_pp_h4","duroc_region_max_h4","aligned_duroc_pp_h4"] if "aligned_duroc_pp_h4" in sd else ["locus","cross_ld_status"]].to_string(index=False));return 0
if __name__=="__main__":raise SystemExit(main())
