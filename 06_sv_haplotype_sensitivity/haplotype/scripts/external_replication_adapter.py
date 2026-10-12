#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np,pandas as pd
REQ=['cohort','locus','trait','chr','pos','variant_id','effect_allele','other_allele','beta','se','p','n','phenotype_definition','genome_build']
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--anchors',type=Path,required=True);p.add_argument('--loci',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();x=pd.read_csv(a.input,sep='\t');miss=set(REQ)-set(x)
 if miss:raise RuntimeError(f'missing columns: {sorted(miss)}')
 x=x.loc[~x.cohort.astype(str).eq('EXAMPLE')].copy(); anc=pd.read_csv(a.anchors,sep='\t'); loci=pd.read_csv(a.loci,sep='\t');x['pos']=pd.to_numeric(x.pos,errors='coerce');x=x.merge(anc[['locus','pos','label','variant_id']].rename(columns={'variant_id':'prespecified_variant_id'}),on=['locus','pos'],how='left').merge(loci[['locus','expected_raw_direction']],on='locus',how='left')
 alleles=x.prespecified_variant_id.astype(str).str.split('_');x['prespecified_ref']=alleles.str[-2];x['prespecified_alt']=alleles.str[-1];x['beta']=pd.to_numeric(x.beta,errors='coerce');x['se']=pd.to_numeric(x.se,errors='coerce')
 x['allele_match']=np.where((x.effect_allele==x.prespecified_alt)&(x.other_allele==x.prespecified_ref),'ALT',np.where((x.effect_allele==x.prespecified_ref)&(x.other_allele==x.prespecified_alt),'REF','MISMATCH'))
 x['aligned_beta_ALT']=np.where(x.allele_match.eq('ALT'),x.beta,np.where(x.allele_match.eq('REF'),-x.beta,np.nan));x['anchor_match']=x.label.notna();x['signed_effect_available']=x.beta.notna()&x.se.notna();x['eligible']=x.anchor_match&x.signed_effect_available&x.allele_match.ne('MISMATCH')&x.genome_build.astype(str).eq('Sscrofa11.1')
 if len(x) and x.duplicated(['cohort','locus','trait','pos']).any():raise RuntimeError('duplicate cohort/locus/trait/position rows')
 x['pair_observed_direction']='not_evaluable';x['pair_direction_concordant']=False
 for (cohort,locus),z in x.loc[x.eligible&x.label.astype(str).str.startswith('primary_')].groupby(['cohort','locus']):
  if z.trait.nunique()!=2:continue
  direction='antagonistic' if float(z.aligned_beta_ALT.prod())<0 else 'synergistic';idx=z.index;x.loc[idx,'pair_observed_direction']=direction;x.loc[idx,'pair_direction_concordant']=direction==str(z.expected_raw_direction.iloc[0])
 a.out.parent.mkdir(parents=True,exist_ok=True);x.to_csv(a.out,sep='\t',index=False);print(x.to_string(index=False));print(f'EXTERNAL_REPLICATION_ADAPTER_COMPLETE eligible={x.eligible.sum() if len(x) else 0}')
if __name__=='__main__':main()
