#!/usr/bin/env python3
import os,re
from pathlib import Path
import pandas as pd
from v20lib import read_table,write_table

def main():
    code=Path(os.environ['CODE_ROOT']); root=Path(os.environ['ANALYSIS_ROOT']); man=read_table(code/'config/frozen_bft_loci.tsv'); rows=[]
    for _,r in man.iterrows():
        log=root/f'work/ld/{r.locus}.primary_vs_landrace.log'; status=root/f'work/ld/{r.locus}.status.tsv'; txt=log.read_text(errors='replace') if log.is_file() else ''
        patterns=[r'R-sq\s*=\s*([0-9.eE+-]+)',r'r\^2\s*=\s*([0-9.eE+-]+)',r'UNPHASED_R2\s+([0-9.eE+-]+)']
        value=None
        for p in patterns:
            m=re.search(p,txt,re.I)
            if m: value=float(m.group(1)); break
        st=read_table(status).iloc[0].status if status.is_file() else 'MISSING'
        if st=='PASS' and value is None: st='LOG_PARSE_FAILED'
        cls='not_available' if value is None else ('high_ld_same_component_possible' if value>=.8 else ('partial_ld' if value>=.2 else 'low_ld_distinct_component'))
        rows.append({'locus':r.locus,'primary_id':r.primary_id_expected,'landrace_lead_id':r.landrace_lead_id,'r2':value,'classification':cls,'status':st,'log':str(log)})
    out=root/'results/tables/ST_V20_02_Landrace_pairwise_LD.tsv'; write_table(pd.DataFrame(rows),out); print(pd.DataFrame(rows).to_string(index=False)); print('PAIR_LD_TABLE='+str(out))
if __name__=='__main__': main()

