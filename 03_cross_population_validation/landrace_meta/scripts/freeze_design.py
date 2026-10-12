#!/usr/bin/env python3
import argparse, hashlib
from pathlib import Path
import pandas as pd
from v19lib import write_table
def sha(p):
    h=hashlib.sha256(); h.update(Path(p).read_bytes()); return h.hexdigest()
def main():
    p=argparse.ArgumentParser(); p.add_argument('--locked-loci',required=True); p.add_argument('--thresholds',required=True); p.add_argument('--out',required=True); a=p.parse_args()
    rows=pd.DataFrame([{'file':'locked_loci.tsv','sha256':sha(a.locked_loci)},{'file':'thresholds.tsv','sha256':sha(a.thresholds)}]); out=Path(a.out)
    if out.is_file() and out.stat().st_size:
        old=pd.read_csv(out,sep='\t')
        if not old.equals(rows): raise RuntimeError('FROZEN_DESIGN_MISMATCH: create a new version instead of overwriting v19')
        print('FROZEN_DESIGN=UNCHANGED_PASS'); return
    write_table(rows,out); print('FROZEN_DESIGN=CREATED_PASS')
if __name__=='__main__': main()

