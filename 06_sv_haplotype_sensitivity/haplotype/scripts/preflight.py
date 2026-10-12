#!/usr/bin/env python3
from __future__ import annotations
import argparse, importlib.util
from pathlib import Path
import pandas as pd

def main():
    p=argparse.ArgumentParser(); p.add_argument('--code',type=Path,required=True); p.add_argument('--v13',type=Path,required=True); p.add_argument('--v15',type=Path,required=True); p.add_argument('--v16',type=Path,required=True); p.add_argument('--v17',type=Path,required=True); p.add_argument('--out',type=Path,required=True); a=p.parse_args()
    rows=[]
    def add(item,path,ok,detail=''):
        rows.append(dict(item=item,path=str(path),status='PASS' if ok else 'FAIL',detail=detail))
    loci=pd.read_csv(a.code/'config/candidate_loci.tsv',sep='\t',dtype={'chr':str})
    anc=pd.read_csv(a.code/'config/anchor_variants.tsv',sep='\t',dtype={'chr':str})
    expected={'P1L0136','P1L0025','P1L0022','P1L0055'}
    add('four_prespecified_loci',a.code/'config/candidate_loci.tsv',set(loci.locus)==expected,str(sorted(loci.locus)))
    add('anchors_complete',a.code/'config/anchor_variants.tsv',set(anc.locus)==expected and anc.groupby('locus').size().min()>=2,f'rows={len(anc)}')
    files={
      'duroc_h5':a.v13/'work/duroc_prepare/candidate_genotypes.h5',
      'duroc_index':a.v13/'work/duroc_prepare/candidate_variant_index.tsv',
      'duroc_phenotypes':a.v13/'work/duroc_prepare/duroc_phenotypes.tsv',
      'yorkshire_screen':a.v15/'results/tables/ST_V15_01_Yorkshire_screen.tsv',
      'largewhite_keep':a.v15/'work/gvm/sample_lists/largewhite.keep',
      'v16_sv_negative':a.v16/'results/tables/ST_V16_06_Duroc_APBB3_SV_summary.tsv',
      'v17_sv_negative':a.v17/'results/tables/ST_V17_07_Duroc_SV_summary.tsv',
    }
    for k,x in files.items(): add(k,x,x.is_file() and x.stat().st_size>0)
    for r in loci.itertuples(index=False):
        for kind in ('phased','unphased'):
            x=a.v15/f'work/gvm/{r.locus}.reference.{kind}.vcf.gz'; add(f'{r.locus}_{kind}_reference',x,x.is_file() and x.stat().st_size>0)
        for suf in ('pcs.tsv','grm.npy'):
            x=a.v13/f'work/duroc_pcs/loco_chr{r.chr}_{suf}'; add(f'chr{r.chr}_{suf}',x,x.is_file() and x.stat().st_size>0)
    for sex in ('male','female','sex_averaged'):
        x=a.code/f'config/pig_recombination_{sex}_1Mb.csv'; add(f'public_recombination_{sex}',x,x.is_file() and x.stat().st_size>0)
    x=a.code/'public_data/nwag322_Supplementary_Table.xlsx'; add('NSR_2026_hybrid_recombination_supplement',x,x.is_file() and x.stat().st_size>0)
    for mod in ('numpy','pandas','scipy','h5py','openpyxl'):
        add(f'python:{mod}',Path('environment'),importlib.util.find_spec(mod) is not None)
    out=pd.DataFrame(rows); a.out.parent.mkdir(parents=True,exist_ok=True); out.to_csv(a.out,sep='\t',index=False); print(out.to_string(index=False))
    if (out.status!='PASS').any(): raise SystemExit('V18_PREFLIGHT=FAIL')
    print('V18_PREFLIGHT=PASS')
if __name__=='__main__': main()
