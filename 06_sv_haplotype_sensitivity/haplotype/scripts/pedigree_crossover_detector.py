#!/usr/bin/env python3
"""Detect crossovers from pre-inferred parental transmission origins.

This script does not infer phase from raw genotypes. Input must contain a
quality-controlled 0/1 parental-haplotype origin at consecutive markers.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
REQ={'family_id','parent_id','offspring_id','parent_sex','chr','pos','transmitted_haplotype','marker_qc'}
def main():
 p=argparse.ArgumentParser();p.add_argument('--transmissions',type=Path,required=True);p.add_argument('--anchors',type=Path,required=True);p.add_argument('--out-events',type=Path,required=True);p.add_argument('--out-summary',type=Path,required=True);p.add_argument('--min-markers-per-meiosis',type=int,default=100);a=p.parse_args();x=pd.read_csv(a.transmissions,sep='\t',dtype={'chr':str});miss=REQ-set(x)
 if miss:raise RuntimeError(f'missing columns: {sorted(miss)}')
 x=x.loc[x.marker_qc.astype(str).str.upper().eq('PASS')].copy();x['pos']=pd.to_numeric(x.pos,errors='coerce');x['transmitted_haplotype']=pd.to_numeric(x.transmitted_haplotype,errors='coerce');x=x.loc[x.pos.notna()&x.transmitted_haplotype.isin([0,1])];x['pos']=x.pos.astype(int)
 anc=pd.read_csv(a.anchors,sep='\t',dtype={'chr':str});intervals=[]
 for locus,z in anc.groupby('locus'):
  if locus=='P1L0055':z=z.loc[z.label.isin(['primary_shared_lead','duroc_shared_lead'])]
  else:z=z.loc[z.label.str.startswith('primary_')]
  lo,hi=sorted(z.pos.astype(int).tolist());intervals.append((locus,str(z.chr.iloc[0]),lo,hi))
 events=[];audit=[];keys=['family_id','parent_id','offspring_id','parent_sex','chr']
 for key,z in x.sort_values(keys+['pos']).groupby(keys,sort=False):
  audit.append(dict(zip(keys,key))|{'n_markers':len(z),'eligible':len(z)>=a.min_markers_per_meiosis})
  if len(z)<a.min_markers_per_meiosis:continue
  prev=None
  for r in z.itertuples(index=False):
   if prev is not None and int(r.transmitted_haplotype)!=int(prev.transmitted_haplotype):
    lo=int(prev.pos);hi=int(r.pos);hit=[l for l,c,a0,a1 in intervals if c==str(r.chr) and hi>=a0 and lo<=a1]
    events.append(dict(family_id=r.family_id,parent_id=r.parent_id,offspring_id=r.offspring_id,parent_sex=r.parent_sex,chr=r.chr,left_marker=lo,right_marker=hi,breakpoint_mid=(lo+hi)//2,left_origin=int(prev.transmitted_haplotype),right_origin=int(r.transmitted_haplotype),candidate_locus=';'.join(hit) if hit else 'none',candidate_interval_overlap=bool(hit),interpretation='observed_transmission_switch_after_upstream_phase_QC'))
   prev=r
 ev=pd.DataFrame(events);au=pd.DataFrame(audit);summary=[]
 for locus,chrom,lo,hi in intervals:
  q=ev.loc[ev.candidate_locus.astype(str).str.contains(locus,regex=False)] if len(ev) else ev
  summary.append(dict(locus=locus,chr=chrom,anchor_low=lo,anchor_high=hi,eligible_meioses=int(au.eligible.sum()),observed_overlap_crossovers=len(q),crossovers_per_1000_meioses=1000*len(q)/au.eligible.sum() if au.eligible.sum() else float('nan'),status='PEDIGREE_OBSERVED' if au.eligible.sum() else 'NOT_TESTABLE_NO_ELIGIBLE_MEIOSES'))
 for out,tab in [(a.out_events,ev),(a.out_summary,pd.DataFrame(summary))]:out.parent.mkdir(parents=True,exist_ok=True);tab.to_csv(out,sep='\t',index=False)
 print(pd.DataFrame(summary).to_string(index=False));print('PEDIGREE_CROSSOVER_DETECTION_COMPLETE')
if __name__=='__main__':main()
