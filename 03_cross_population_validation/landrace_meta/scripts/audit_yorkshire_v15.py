#!/usr/bin/env python3
import argparse, glob
from pathlib import Path
import pandas as pd
from v19lib import write_table
def main():
    p=argparse.ArgumentParser(); p.add_argument('--v15-root',required=True); p.add_argument('--out',required=True); a=p.parse_args(); root=Path(a.v15_root)
    patterns=['**/*Yorkshire*','**/BF100*','**/LMA100*','**/D100*','results/tables/ST_V15_01_Yorkshire_screen.tsv']
    files=[]
    for pat in patterns:
        for f in root.glob(pat):
            if f.is_file(): files.append({'path':str(f),'bytes':f.stat().st_size})
    d=pd.DataFrame(files).drop_duplicates() if files else pd.DataFrame(columns=['path','bytes'])
    d['audit_conclusion']='FIGSHARE_30985417_ALREADY_USED_V15_DO_NOT_COUNT_AGAIN'
    write_table(d,a.out); print(f'YORKSHIRE_V15_AUDIT files={len(d)}')
if __name__=='__main__': main()

