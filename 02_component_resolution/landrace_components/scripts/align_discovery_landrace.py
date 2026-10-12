#!/usr/bin/env python3
import os
from pathlib import Path
import numpy as np, pandas as pd
from v20lib import ambiguous,comp,norm_chr,parse_id,read_table,write_table

def standardize(d):
    ren={}
    for target,cands in {'CHR':['CHR','#CHROM','CHROM'],'BP':['BP','POS'],'A1':['A1','ALT'],'A2':['A2','REF'],'BETA':['BETA','b'],'SE':['SE','se'],'P':['P','p'],'EAF':['EAF','AF1','A1FREQ','freq'],'SNP':['SNP','ID']}.items():
        if target not in d:
            for c in cands:
                if c in d: ren[c]=target; break
    d=d.rename(columns=ren).copy(); d['CHR']=d.CHR.map(norm_chr); d['BP']=pd.to_numeric(d.BP,errors='coerce')
    for c in ['A1','A2']: d[c]=d[c].astype(str).str.upper()
    for c in ['BETA','SE','P','EAF']:
        if c in d: d[c]=pd.to_numeric(d[c],errors='coerce')
    return d

def choose(d,c,bp,alleles=None):
    x=d[(d.CHR==str(c))&(d.BP==int(bp))].copy()
    if alleles:
        want=set(a.upper() for a in alleles); y=x[x.apply(lambda z:set([z.A1,z.A2])==want,axis=1)]
        if len(y): x=y
    return x.iloc[0] if len(x)==1 else (x.sort_values('P').iloc[0] if len(x) else None)

def align(dis,land):
    a1,a2,b1,b2=dis.A1,dis.A2,land.A1,land.A2
    direct=b1==a1 and b2==a2; swap=b1==a2 and b2==a1
    strand=comp(b1)==a1 and comp(b2)==a2; strand_swap=comp(b1)==a2 and comp(b2)==a1
    mode='direct' if direct else ('swap' if swap else ('strand' if strand else ('strand_swap' if strand_swap else 'unresolved')))
    flip=mode in {'swap','strand_swap'}; beta=float(land.BETA)*(-1 if flip else 1); eaf=float(land.EAF) if 'EAF' in land and pd.notna(land.EAF) else np.nan
    if flip and np.isfinite(eaf): eaf=1-eaf
    if ambiguous(a1,a2):
        de=float(dis.EAF) if 'EAF' in dis and pd.notna(dis.EAF) else np.nan
        if not (np.isfinite(de) and np.isfinite(eaf) and abs(de-eaf)<=.15): mode='ambiguous_unresolved'
    return mode,beta,eaf

def main():
    env=os.environ; code=Path(env['CODE_ROOT']); root=Path(env['ANALYSIS_ROOT']); loci=read_table(code/'config/frozen_bft_loci.tsv')
    discovery=standardize(read_table(env['DISCOVERY_SUMSTATS'])); land=standardize(read_table(env['LAND_SUMSTATS']))
    factor=1.0; factor_source='default_1'
    q=read_table(env['DISCOVERY_HARM_QC'])
    if {'trait','direction'}.issubset(q.columns) and (q.trait.astype(str)=='BFT').any():
        factor=float(q.loc[q.trait.astype(str)=='BFT','direction'].iloc[0]); factor_source='harmonization_qc'
    rows=[]
    for _,l in loci.iterrows():
        for role,bp,vid in [('frozen_primary',l.primary_bp,l.primary_id_expected),('landrace_lead',l.landrace_lead_bp,l.landrace_lead_id)]:
            parsed=parse_id(vid); alleles=parsed[2:4] if parsed else None
            lr=choose(land,l.chr,bp,alleles); dr=choose(discovery,l.chr,bp,alleles)
            base={'locus':l.locus,'site_role':role,'chr':l.chr,'bp':bp,'expected_id':vid,'discovery_direction_factor':factor,'factor_source':factor_source}
            if lr is None or dr is None:
                rows.append({**base,'status':'MISSING_DISCOVERY' if dr is None else 'MISSING_LANDRACE'}); continue
            mode,lb,eaf=align(dr,lr); db=float(dr.BETA); db_raw=db/factor if factor else np.nan
            resolved=mode in {'direct','swap','strand','strand_swap'}
            rows.append({**base,'discovery_snp':dr.SNP,'discovery_a1':dr.A1,'discovery_a2':dr.A2,'discovery_beta_stored':db,
                'discovery_beta_raw_bft':db_raw,'discovery_p':dr.P,'discovery_eaf':dr.EAF if 'EAF' in dr else np.nan,
                'landrace_snp':lr.SNP,'landrace_a1_original':lr.A1,'landrace_a2_original':lr.A2,'landrace_beta_original':lr.BETA,
                'landrace_beta_aligned_raw_bft':lb if resolved else np.nan,'landrace_beta_on_discovery_scale':lb*factor if resolved else np.nan,
                'landrace_p':lr.P,'landrace_eaf_aligned':eaf,'alignment':mode,
                'direction_concordant_raw_bft':bool(resolved and np.sign(db_raw)==np.sign(lb)),
                'direction_concordant_discovery_scale':bool(resolved and np.sign(db)==np.sign(lb*factor)),
                'status':'PASS' if resolved else 'BLOCKED_ALLELE_AMBIGUITY'})
    out=root/'results/tables/ST_V20_03_Discovery_Landrace_allele_alignment.tsv'; write_table(pd.DataFrame(rows),out)
    print(pd.DataFrame(rows).to_string(index=False)); print('ALLELE_ALIGNMENT_TABLE='+str(out))
if __name__=='__main__': main()

