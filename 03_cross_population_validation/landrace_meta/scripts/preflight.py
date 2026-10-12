#!/usr/bin/env python3
import argparse, os, shutil, sys
from pathlib import Path
import pandas as pd
from v19lib import md5, write_table

def main():
    p=argparse.ArgumentParser(); p.add_argument('--code-root',required=True); p.add_argument('--public-root',required=True)
    p.add_argument('--analysis-root',required=True); p.add_argument('--v15-root',required=True); a=p.parse_args()
    code=Path(a.code_root); pub=Path(a.public_root); out=Path(a.analysis_root)/'results/qc'; out.mkdir(parents=True,exist_ok=True)
    man=pd.read_csv(code/'PUBLIC_DATA_MANIFEST.tsv',sep='\t')
    rows=[]
    for _,r in man.iterrows():
        f=pub/r.filename; exists=f.is_file() and f.stat().st_size>0
        got_size=f.stat().st_size if exists else 0; got_md5=md5(f) if exists else ''
        rows.append(dict(dataset=r.dataset,path=str(f),exists=exists,expected_bytes=int(r.expected_bytes),observed_bytes=got_size,
                         size_pass=exists and got_size==int(r.expected_bytes),md5=got_md5,md5_pass=exists and got_md5==r.md5))
    d=pd.DataFrame(rows); write_table(d,out/'public_file_integrity.tsv')
    tools=[]
    for name in ['python','Rscript','plink2','plink','gcta64','gcta','bcftools','tabix']:
        path=shutil.which(name); tools.append({'tool':name,'path':path or 'MISSING','available':bool(path)})
    write_table(pd.DataFrame(tools),out/'tool_inventory.tsv')
    v15=Path(a.v15_root)
    candidates=[v15/'results/tables/ST_V15_01_Yorkshire_screen.tsv',v15/'results/qc/yorkshire_full_download_gate.tsv']
    write_table(pd.DataFrame([{'expected':str(x),'exists':x.is_file() and x.stat().st_size>0} for x in candidates]),out/'yorkshire_v15_audit.tsv')
    required=d[~d.dataset.str.startswith('LargeWhite')]
    if not bool(required.md5_pass.all()):
        missing=', '.join(required.loc[~required.md5_pass,'dataset'])
        raise SystemExit('PUBLIC_PREFLIGHT_FAIL: '+missing)
    print('PUBLIC_PREFLIGHT=PASS')
    print('LARGEWHITE_STATUS='+('DOWNLOADED_BUT_MARKER_MAP_REQUIRED' if bool(d[d.dataset.str.startswith('LargeWhite')].md5_pass.all()) else 'DOWNLOAD_INCOMPLETE'))

if __name__=='__main__': main()

