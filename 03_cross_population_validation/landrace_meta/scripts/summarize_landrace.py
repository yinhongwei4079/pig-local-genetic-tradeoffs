#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from v19lib import parse_snp, read_table, write_table

def primary_for_bft(row):
    if str(row.trait1) == 'BFT': return str(row.primary_lead_trait1)
    if str(row.trait2) == 'BFT': return str(row.primary_lead_trait2)
    return ''

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--locked-sumstats',required=True)
    p.add_argument('--locked-loci',required=True)
    p.add_argument('--out',required=True)
    a=p.parse_args()
    d=read_table(a.locked_sumstats); loci=read_table(a.locked_loci)
    if 'BP' not in d.columns and 'POS' in d.columns: d=d.rename(columns={'POS':'BP'})
    need={'locus','CHR','BP','SNP','BETA','SE','P'}
    miss=sorted(need-set(d.columns))
    if miss: raise RuntimeError('Landrace locked sumstats missing columns: '+','.join(miss))
    for c in ['BP','BETA','SE','P']: d[c]=pd.to_numeric(d[c],errors='coerce')
    rows=[]
    for _,l in loci.iterrows():
        if 'BFT' not in {str(l.trait1),str(l.trait2)}: continue
        x=d[(d.locus.astype(str)==str(l.locus))&d.P.notna()].copy()
        n=len(x); alpha=0.05/n if n else float('nan')
        lead=x.sort_values('P').iloc[0] if n else None
        primary=primary_for_bft(l); parsed=parse_snp(primary); primary_bp=parsed[1] if parsed else None
        at_primary=x[x.BP==primary_bp].sort_values('P').iloc[0] if primary_bp is not None and (x.BP==primary_bp).any() else None
        rows.append({
            'cohort':'Landrace_5923','breed':'Landrace','locus':l.locus,'trait':'BFT',
            'chr':l.chr,'start':l.start,'end':l.end,'n_variants':n,'regional_alpha':alpha,
            'lead_snp':lead.SNP if lead is not None else 'NA','lead_bp':int(lead.BP) if lead is not None else pd.NA,
            'lead_a1':lead.A1 if lead is not None and 'A1' in x.columns else 'NA',
            'lead_a2':lead.A2 if lead is not None and 'A2' in x.columns else 'NA',
            'lead_beta':lead.BETA if lead is not None else pd.NA,'lead_se':lead.SE if lead is not None else pd.NA,
            'lead_p':lead.P if lead is not None else pd.NA,
            'regional_significant':bool(lead is not None and lead.P<alpha),
            'frozen_primary_lead':primary,'frozen_primary_bp':primary_bp,
            'lead_distance_to_frozen_bp':abs(int(lead.BP)-primary_bp) if lead is not None and primary_bp is not None else pd.NA,
            'frozen_coordinate_present':at_primary is not None,
            'frozen_coordinate_beta':at_primary.BETA if at_primary is not None else pd.NA,
            'frozen_coordinate_p':at_primary.P if at_primary is not None else pd.NA,
            'direction_status':'PENDING_DISCOVERY_EFFECT_ALLELE_ALIGNMENT',
            'status':'PASS' if n else 'NO_VARIANTS_IN_LOCKED_WINDOW'})
    out=pd.DataFrame(rows); write_table(out,a.out)
    print(out[['locus','n_variants','lead_snp','lead_p','regional_alpha','regional_significant','lead_distance_to_frozen_bp']].to_string(index=False))
    print('LANDRACE_REGION_SUMMARY='+str(Path(a.out)))

if __name__=='__main__': main()
