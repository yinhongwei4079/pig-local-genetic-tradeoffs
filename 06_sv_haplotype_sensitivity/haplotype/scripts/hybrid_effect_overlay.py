#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np,pandas as pd
def clean(df):
 df=df.copy();df.columns=[str(x).replace('\u200b','').strip() for x in df.columns];return df
def pct(a,x):
 a=pd.to_numeric(a,errors='coerce').dropna().to_numpy();return float(100*(np.sum(a<x)+.5*np.sum(a==x))/len(a)) if len(a) and np.isfinite(x) else np.nan
def main():
 p=argparse.ArgumentParser();p.add_argument('--xlsx',type=Path,required=True);p.add_argument('--loci',type=Path,required=True);p.add_argument('--anchors',type=Path,required=True);p.add_argument('--out-windows',type=Path,required=True);p.add_argument('--out-summary',type=Path,required=True);a=p.parse_args()
 s1=clean(pd.read_excel(a.xlsx,sheet_name='Table S1',header=1));s4=clean(pd.read_excel(a.xlsx,sheet_name='Table S4',header=1));loci=pd.read_csv(a.loci,sep='\t');anc=pd.read_csv(a.anchors,sep='\t')
 s1=s1.rename(columns={'Chromosome':'chr','Window Start (bp)':'start','Window End (bp)':'end','Number of recombination events in paternal genome':'paternal_events','Number of recombination events in maternal genome':'maternal_events'})
 s4=s4.rename(columns={'Chromosome':'chr','Window Start (bp)':'start','Window End (bp)':'end','λ':'lambda','Class':'hybrid_class'})
 for z in (s1,s4):
  for c in ('chr','start','end'):z[c]=pd.to_numeric(z[c],errors='coerce')
 s1['total_parental_origin_events']=pd.to_numeric(s1.paternal_events,errors='coerce').fillna(0)+pd.to_numeric(s1.maternal_events,errors='coerce').fillna(0)
 s1['coord_bin']=np.floor(((s1.start+s1.end)/2)/100000).astype('Int64');s4['coord_bin']=np.floor(((s4.start+s4.end)/2)/100000).astype('Int64')
 windows=[];summ=[]
 for r in loci.itertuples(index=False):
  z=anc.loc[anc.locus.eq(r.locus)]
  if r.locus=='P1L0055':pair=z.loc[z.label.isin(['primary_shared_lead','duroc_shared_lead'])]
  else:pair=z.loc[z.label.str.startswith('primary_')]
  lo,hi=sorted(pair.pos.astype(int).tolist());w4=s4.loc[(s4.chr.eq(int(r.chr)))&(s4.end>=lo)&(s4.start<=hi)].copy();w1=s1.loc[(s1.chr.eq(int(r.chr)))&(s1.end>=lo)&(s1.start<=hi)].copy()
  w=w4.merge(w1[['chr','coord_bin','total_parental_origin_events']],on=['chr','coord_bin'],how='left',validate='one_to_one');w.insert(0,'locus',r.locus);windows.append(w)
  lam=pd.to_numeric(w['lambda'],errors='coerce');fst=pd.to_numeric(w['FST'],errors='coerce');ev=pd.to_numeric(w.total_parental_origin_events,errors='coerce').fillna(0);mode=w.hybrid_class.mode();mode=str(mode.iloc[0]) if len(mode) else 'not_available'
  glambda=pd.to_numeric(s4['lambda'],errors='coerce');gfst=pd.to_numeric(s4['FST'],errors='coerce');gev=pd.to_numeric(s1.total_parental_origin_events,errors='coerce')
  summ.append(dict(locus=r.locus,chr=r.chr,anchor_low=lo,anchor_high=hi,n_100kb_windows=len(w),mean_lambda=lam.mean(),mean_FST=fst.mean(),modal_hybrid_class=mode,total_recombination_events=int(ev.sum()),mean_lambda_genomewide_percentile=pct(glambda,lam.mean()),mean_FST_genomewide_percentile=pct(gfst,fst.mean()),mean_window_event_percentile=pct(gev,ev.mean()),source_population='LargeWhite_x_Min_F2',interpretation='external_region_context_not_trait_replication'))
 W=pd.concat(windows,ignore_index=True,sort=False);S=pd.DataFrame(summ)
 for out,tab in [(a.out_windows,W),(a.out_summary,S)]:out.parent.mkdir(parents=True,exist_ok=True);tab.to_csv(out,sep='\t',index=False)
 print(S.to_string(index=False));print('NSR_HYBRID_EFFECT_OVERLAY_COMPLETE')
if __name__=='__main__':main()
