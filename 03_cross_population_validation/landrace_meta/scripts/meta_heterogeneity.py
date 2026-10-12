#!/usr/bin/env python3
import argparse, glob
from pathlib import Path
import pandas as pd
from v19lib import allele_harmonize, ivw_meta, read_table, write_table

def align_group(g):
    g=g.sort_values(['cohort','SNP']).drop_duplicates('cohort').copy()
    ref=g.iloc[[0]][['CHR','BP','A1','A2']]
    a,audit=allele_harmonize(g,ref,drop_ambiguous=True)
    return a,audit

def one_meta(g):
    a,_=align_group(g)
    if a.cohort.nunique()<2: return None
    m=ivw_meta(a.BETA,a.SE); signs=a.BETA.apply(lambda x: 1 if x>0 else (-1 if x<0 else 0))
    m.update({'locus':a.locus.iloc[0],'trait':a.trait.iloc[0],
        'SNP':f'{a.CHR.iloc[0]}_{int(a.BP.iloc[0])}_{a.A1.iloc[0]}_{a.A2.iloc[0]}',
        'CHR':a.CHR.iloc[0],'BP':int(a.BP.iloc[0]),'A1':a.A1.iloc[0],'A2':a.A2.iloc[0],
        'cohorts':';'.join(sorted(a.cohort.astype(str).unique())),
        'breeds':';'.join(sorted(a.breed.astype(str).unique())),
        'direction_concordant':bool((signs!=0).all() and signs.nunique()==1)}); return m

def main():
    p=argparse.ArgumentParser(); p.add_argument('--input-dir',required=True); p.add_argument('--out-dir',required=True); a=p.parse_args()
    files=[x for x in glob.glob(str(Path(a.input_dir)/'*.locked.tsv*')) if Path(x).stat().st_size]
    tabs=[read_table(x) for x in files]; tabs=[x for x in tabs if len(x)]
    out=Path(a.out_dir); out.mkdir(parents=True,exist_ok=True)
    if not tabs:
        write_table(pd.DataFrame(columns=['locus','trait','SNP','status']),out/'cross_breed_meta.tsv')
        write_table(pd.DataFrame(columns=['locus','trait','SNP','excluded_breed','status']),out/'leave_one_breed_out.tsv'); print('META=WAITING_AUTHOR_DATA'); return
    d=pd.concat(tabs,ignore_index=True).drop_duplicates(['cohort','trait','CHR','BP'])
    groups=list(d.groupby(['locus','trait','CHR','BP'],dropna=False))
    meta_rows=[one_meta(g) for _,g in groups if g.cohort.nunique()>=2]
    meta=pd.DataFrame([x for x in meta_rows if x is not None]); write_table(meta,out/'cross_breed_meta.tsv')
    audits=[]
    for key,g in groups:
        if g.cohort.nunique()<2: continue
        a,au=align_group(g)
        audits.append({'locus':key[0],'trait':key[1],'CHR':key[2],'BP':key[3],
                       'input_cohorts':g.cohort.nunique(),'aligned_cohorts':a.cohort.nunique(),
                       'removed':len(g)-len(a)})
    write_table(pd.DataFrame(audits),out/'allele_alignment_audit.tsv')
    loo=[]
    for key,g in d.groupby(['locus','trait','CHR','BP'],dropna=False):
        a,_=align_group(g)
        for breed in sorted(a.breed.unique()):
            x=a[a.breed!=breed]
            if x.cohort.nunique()<2: continue
            q=ivw_meta(x.BETA,x.SE); q.update({'locus':key[0],'trait':key[1],
                'SNP':f'{key[2]}_{int(key[3])}_{x.A1.iloc[0]}_{x.A2.iloc[0]}',
                'CHR':key[2],'BP':int(key[3]),'A1':x.A1.iloc[0],'A2':x.A2.iloc[0],
                'excluded_breed':breed,'remaining_cohorts':';'.join(sorted(x.cohort.unique()))}); loo.append(q)
    write_table(pd.DataFrame(loo),out/'leave_one_breed_out.tsv'); print(f'META_COMPLETE variants={len(meta)} loo={len(loo)}')

if __name__=='__main__': main()
