#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from v19lib import read_table, write_table

def overlap_bed(variants, bed, label):
    b=pd.read_csv(bed,sep='\t',comment='#',header=None,usecols=[0,1,2],names=['CHR','START','END'])
    b.CHR=b.CHR.astype(str).str.replace('chr','',regex=False); rows=[]
    for _,v in variants.iterrows():
        x=b[(b.CHR==str(v.CHR).replace('chr',''))&(b.START<=int(v.BP))&(b.END>=int(v.BP))]
        if len(x): rows.append({**v.to_dict(),'annotation':label,'overlap_n':len(x)})
    return rows

def main():
    p=argparse.ArgumentParser(); p.add_argument('--meta',required=True); p.add_argument('--credible-variants',required=True)
    p.add_argument('--annotation-manifest',required=True); p.add_argument('--out-dir',required=True); a=p.parse_args()
    out=Path(a.out_dir); out.mkdir(parents=True,exist_ok=True); meta=read_table(a.meta) if Path(a.meta).stat().st_size else pd.DataFrame()
    passed=meta[(meta.get('k',pd.Series(dtype=float))>=2)&(meta.get('p_fe',pd.Series(dtype=float))<.01)&
                (meta.get('I2',pd.Series(dtype=float))<=75)&
                (meta.get('direction_concordant',pd.Series(False,index=meta.index)).fillna(False).astype(bool))] if len(meta) else pd.DataFrame()
    if not len(passed):
        write_table(pd.DataFrame([{'gate':'independent_genetic_evidence','status':'STOP','detail':'No pre-specified variant-trait row met k>=2, direction concordance, meta P<0.01 and I2<=75'}]),out/'functional_gate.tsv')
        print('FUNCTIONAL_GATE=STOP'); return
    v=read_table(a.credible_variants); m=pd.read_csv(a.annotation_manifest,sep='\t'); rows=[]
    for _,r in m.iterrows():
        if not Path(r.path).is_file(): continue
        rows.extend(overlap_bed(v,Path(r.path),f'{r.assay}:{r.tissue}:{r.source}'))
    write_table(pd.DataFrame(rows),out/'credible_variant_regulatory_overlap.tsv')
    write_table(pd.DataFrame([{'gate':'independent_genetic_evidence','status':'PASS','detail':f'{len(passed)} meta-significant variant-trait rows'}]),out/'functional_gate.tsv')
    print(f'FUNCTIONAL_GATE=PASS overlaps={len(rows)}')
if __name__=='__main__': main()
