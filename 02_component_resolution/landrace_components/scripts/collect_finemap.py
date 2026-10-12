#!/usr/bin/env python3
import os,glob
from pathlib import Path
import pandas as pd
from v20lib import read_table,write_table
def main():
    root=Path(os.environ['ANALYSIS_ROOT']); work=root/'work/finemap'
    v=[read_table(p) for p in glob.glob(str(work/'*/result.susie.tsv')) if Path(p).stat().st_size]
    c=[read_table(p) for p in glob.glob(str(work/'*/result.cs.tsv')) if Path(p).stat().st_size]
    v=[x for x in v if len(x)];c=[x for x in c if len(x)]
    vd=pd.concat(v,ignore_index=True) if v else pd.DataFrame(columns=['component_id','locus','SNP','pip','cs_id','in_credible_set'])
    cd=pd.concat(c,ignore_index=True) if c else pd.DataFrame(columns=['component_id','locus','cs_id','n_variants','lead_snp','lead_pip'])
    write_table(vd,root/'results/tables/ST_V20_07_Landrace_finemap_variants.tsv')
    write_table(cd,root/'results/tables/ST_V20_07b_Landrace_credible_sets.tsv')
    print(f'FINEMAP_COLLECTED variants={len(vd)} credible_sets={len(cd)}')
if __name__=='__main__':main()
