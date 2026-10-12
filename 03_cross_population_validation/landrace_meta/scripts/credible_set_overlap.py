#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from v19lib import read_table, write_table

def main():
    p=argparse.ArgumentParser(); p.add_argument('--finemap-index',required=True); p.add_argument('--out',required=True); a=p.parse_args()
    idx=pd.read_csv(a.finemap_index,sep='\t'); rows=[]
    for (loc,trait),g in idx.groupby(['locus','trait']):
        sets={}
        for _,r in g.iterrows():
            f=Path(r.credible_set_file)
            if not f.is_file() or not f.stat().st_size: continue
            x=read_table(f); flag=x['in_credible_set'].astype(bool) if 'in_credible_set' in x else pd.Series(True,index=x.index)
            sets[r.cohort]=set(x.loc[flag,'SNP'].astype(str))
        names=sorted(sets)
        for i in range(len(names)):
            for j in range(i+1,len(names)):
                a1,a2=names[i],names[j]; inter=sets[a1]&sets[a2]; union=sets[a1]|sets[a2]
                rows.append({'locus':loc,'trait':trait,'cohort1':a1,'cohort2':a2,'n1':len(sets[a1]),'n2':len(sets[a2]),
                    'intersection_n':len(inter),'jaccard':len(inter)/len(union) if union else 0,'shared_variants':';'.join(sorted(inter)),
                    'interpretation':'same_component_supported' if inter else 'no_exact_CS_overlap'})
    write_table(pd.DataFrame(rows),a.out); print(f'CREDIBLE_SET_OVERLAP={len(rows)}')

if __name__=='__main__': main()

