#!/usr/bin/env python3
import argparse, datetime
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from v19lib import read_table, write_table

def read0(p):
    try: return read_table(p) if Path(p).is_file() and Path(p).stat().st_size else pd.DataFrame()
    except Exception: return pd.DataFrame()

def main():
    p=argparse.ArgumentParser(); p.add_argument('--analysis-root',required=True); p.add_argument('--code-root',required=True); a=p.parse_args()
    root=Path(a.analysis_root); res=root/'results'; tables=res/'tables'; qc=res/'qc'; manuscript=res/'manuscript'; manuscript.mkdir(parents=True,exist_ok=True)
    items=[('Locked_loci',Path(a.code_root)/'config/locked_loci.tsv'),('Public_status',qc/'public_dataset_status.tsv'),
      ('Duroc_FE_region',tables/'ST_V19_02_Duroc_FE_region_summary.tsv'),('ThreeBreed_literature',tables/'ST_V19_03_threebreed_published_significant_overlap.tsv'),
      ('Landrace_region',tables/'ST_V19_04_Landrace_region_summary.tsv'),('Meta',tables/'ST_V19_05_cross_breed_meta.tsv'),
      ('LOBO',tables/'ST_V19_06_leave_one_breed_out.tsv'),('CS_overlap',tables/'ST_V19_07_credible_set_overlap.tsv'),
      ('P1L0136_coloc',tables/'ST_V19_08_P1L0136_skeletal_coloc.tsv'),('P1L0136_mediation',tables/'ST_V19_09_P1L0136_mediation.tsv'),
      ('Functional_gate',qc/'functional_gate.tsv')]
    wb=Workbook(); wb.remove(wb.active); counts=[]
    for name,path in items:
        d=read0(path); ws=wb.create_sheet(name[:31]); ws.append(list(d.columns) if len(d.columns) else ['status'])
        if len(d):
            for row in d.itertuples(index=False,name=None): ws.append([None if pd.isna(x) else x for x in row])
        else: ws.append(['NOT_AVAILABLE_OR_WAITING'])
        counts.append({'table':name,'rows':len(d),'path':str(path)})
    xlsx=res/'Project1_v19_integrated_replication_tables.xlsx'; wb.save(xlsx); write_table(pd.DataFrame(counts),qc/'workbook_inventory.tsv')
    status=read0(qc/'public_dataset_status.tsv'); duroc=read0(tables/'ST_V19_02_Duroc_FE_region_summary.tsv'); land=read0(tables/'ST_V19_04_Landrace_region_summary.tsv'); meta=read0(tables/'ST_V19_05_cross_breed_meta.tsv')
    land_sig=int(land.get('regional_significant',pd.Series(dtype=object)).fillna(False).astype(str).str.lower().isin(['true','1','yes']).sum()) if len(land) else 0
    text=['# Project 1 v19 interim results','',f'Generated: {datetime.datetime.now().isoformat()}','',
      '## Frozen design','The five loci, trait directions, windows and thresholds were frozen before v19 replication. No new primary locus was selected.','',
      '## Public data','Yorkshire Figshare 30985417 is treated as the already-used v15 negative replication and was not counted again. '
      'Landrace is processed with an individual-level sparse-GRM fastGWA model. Large White remains non-testable until the SNP-to-coordinate/allele map is supplied. '
      'Duroc RFI/FCR results are regional screens pending a complete build and allele audit.','',
      f'Duroc locked-region rows: {len(duroc)}; Landrace BFT frozen windows: {len(land)}, regionally significant: {land_sig}; cross-cohort meta rows currently available: {len(meta)}.','',
      '## Interpretation boundary','A high PP.H4, eQTL, SV, single-cell signal or regulatory overlap is not independent trait replication. '
      'FAANG/Hi-C annotation is activated only after the pre-specified independent genetic gate passes. ABCD4–VRTN mediation requires skeletal and meat traits in the same animals.','',
      '## Pending data','Canadian Duroc, three-breed BF/LMD, Pietrain BF/LMD and carcass/skeletal cohorts remain requested. Until they arrive, JASB-level claims must remain provisional.']
    (manuscript/'v19_interim_results.md').write_text('\n'.join(text),encoding='utf-8')
    gates=[]
    for name,path in [('public_status',qc/'public_dataset_status.tsv'),('duroc_screen',tables/'ST_V19_02_Duroc_FE_region_summary.tsv'),
                      ('landrace_region',tables/'ST_V19_04_Landrace_region_summary.tsv'),('workbook',xlsx)]:
        gates.append({'gate':name,'status':'PASS' if path.is_file() and path.stat().st_size else 'FAIL','detail':str(path)})
    gates += [{'gate':'author_replication','status':'PASS' if len(meta) else 'WAITING','detail':len(meta)},
              {'gate':'functional_annotation','status':'GATED','detail':'Run only after independent genetic PASS'}]
    write_table(pd.DataFrame(gates),qc/'v19_final_gates.tsv'); print(f'V19_REPORT_COMPLETE={xlsx}')
if __name__=='__main__': main()
