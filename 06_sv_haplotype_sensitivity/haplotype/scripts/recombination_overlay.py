#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np,pandas as pd
def main():
 p=argparse.ArgumentParser();p.add_argument('--loci',type=Path,required=True);p.add_argument('--anchors',type=Path,required=True);p.add_argument('--male',type=Path,required=True);p.add_argument('--female',type=Path,required=True);p.add_argument('--average',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
 loci=pd.read_csv(a.loci,sep='\t',dtype={'chr':str});anc=pd.read_csv(a.anchors,sep='\t',dtype={'chr':str});rows=[]
 for sex,path in [('male',a.male),('female',a.female),('sex_averaged',a.average)]:
  mp=pd.read_csv(path,dtype={'chr':str});mp['recombination_rate']=pd.to_numeric(mp.recombination_rate); genome=mp.recombination_rate.dropna().to_numpy()
  for r in loci.itertuples(index=False):
   z=anc.loc[anc.locus.eq(r.locus)]
   if r.locus=='P1L0055':pair=z.loc[z.label.isin(['primary_shared_lead','duroc_shared_lead'])]
   else:pair=z.loc[z.label.str.startswith('primary_')]
   lo,hi=sorted(pair.pos.astype(int).tolist());q=mp.loc[mp.chr.eq(str(r.chr))].copy();q['overlap']=(np.minimum(q.window_end,hi)-np.maximum(q.window_start,lo)+1).clip(lower=0);q=q.loc[q.overlap>0]
   # Published values are interval recombination fractions; scale each 1-Mb window by overlap.
   morgans=float((q.recombination_rate*q.overlap/(q.window_end-q.window_start+1)).sum());haldane=(1-np.exp(-2*morgans))/2
   local=mp.loc[(mp.chr.eq(str(r.chr)))&(mp.window_start<=((lo+hi)//2))&(mp.window_end>=((lo+hi)//2)),'recombination_rate'];center=float(local.iloc[0]) if len(local) else np.nan
   pct=float(100*np.mean(genome<=center)) if np.isfinite(center) else np.nan
   rows.append(dict(locus=r.locus,chr=r.chr,sex=sex,anchor_low=lo,anchor_high=hi,physical_distance_bp=hi-lo,genetic_distance_M=morgans,genetic_distance_cM=100*morgans,haldane_recombination_probability=haldane,expected_recombinant_gametes_per_1000=1000*haldane,center_1Mb_rate=center,genomewide_rate_percentile=pct,interpretation='public_map_potential_not_observed_crossovers'))
 out=pd.DataFrame(rows);a.out.parent.mkdir(parents=True,exist_ok=True);out.to_csv(a.out,sep='\t',index=False);print(out.to_string(index=False));print('RECOMBINATION_OVERLAY_COMPLETE')
if __name__=='__main__':main()
