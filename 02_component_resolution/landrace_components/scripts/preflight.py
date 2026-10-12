#!/usr/bin/env python3
import os, shutil, subprocess
from pathlib import Path
import pandas as pd
from v20lib import write_table

def main():
    env=os.environ; root=Path(env['ANALYSIS_ROOT']); out=root/'results/qc'; out.mkdir(parents=True,exist_ok=True)
    files=[env['LAND_PREFIX']+x for x in ['.bed','.bim','.fam']]+[env['LAND_SUMSTATS'],env['DISCOVERY_SUMSTATS'],env['DISCOVERY_HARM_QC'],env['DISCOVERY_CS'],str(Path(env['CODE_ROOT'])/'config/frozen_bft_loci.tsv')]
    fr=pd.DataFrame([{'path':x,'exists':Path(x).is_file() and Path(x).stat().st_size>0,'bytes':Path(x).stat().st_size if Path(x).is_file() else 0} for x in files])
    write_table(fr,out/'ST_V20_00_file_preflight.tsv')
    tools=[]
    for x in ['python','Rscript','plink2','gcta']:
        q=shutil.which(x); tools.append({'tool':x,'path':q or 'MISSING','available':bool(q)})
    tr=pd.DataFrame(tools); write_table(tr,out/'ST_V20_00_tool_preflight.tsv')
    if not fr.exists.all(): raise RuntimeError('Missing required files: '+','.join(fr.loc[~fr.exists,'path']))
    if not tr.available.all(): raise RuntimeError('Missing tools: '+','.join(tr.loc[~tr.available,'tool']))
    r=subprocess.run(['Rscript','-e','stopifnot(requireNamespace("data.table",quietly=TRUE),requireNamespace("susieR",quietly=TRUE),requireNamespace("coloc",quietly=TRUE))'],capture_output=True,text=True)
    if r.returncode: raise RuntimeError('Required R packages unavailable: '+r.stderr[-1000:])
    print('V20_PREFLIGHT=PASS')
if __name__=='__main__': main()
