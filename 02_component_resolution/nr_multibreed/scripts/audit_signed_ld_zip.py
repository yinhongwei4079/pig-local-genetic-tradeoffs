#!/usr/bin/env python3
"""Stream-audit received text PLINK2 .unphased.vcor1 matrices inside a ZIP."""
from __future__ import annotations
import argparse,csv,json,zipfile
from pathlib import Path

BREEDS=("Duroc","Landrace","Yorkshire","Pietrain")
def breed(name):
    low=name.lower()
    for b in BREEDS[:3]:
        if b.lower() in low:return b
    return "Pietrain" if "train" in low else None

ap=argparse.ArgumentParser();ap.add_argument('--signed-zip',type=Path,required=True);ap.add_argument('--summary-zip',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
rows=[]
with zipfile.ZipFile(a.signed_zip) as rz,zipfile.ZipFile(a.summary_zip) as sz:
    rn=[x.filename for x in rz.infolist() if not x.is_dir()];sn=[x.filename for x in sz.infolist() if not x.is_dir()]
    for b in BREEDS:
        vm=next(x for x in rn if breed(x)==b and x.endswith('.vcor1.vars'));mm=next(x for x in rn if breed(x)==b and x.endswith('.vcor1'));sm=next(x for x in sn if breed(x)==b and x.endswith('GWAS_summary.txt'))
        with rz.open(vm) as fh:ids=[x.decode().strip() for x in fh if x.strip()]
        with sz.open(sm) as fh:
            header=fh.readline();sids=[x.decode().split('\t',1)[0] for x in fh if x.strip()]
        n=len(ids);bad_cols=0;nrow=0;diag_errors=0;sample_min=1.0;sample_max=-1.0;sample_negative=0
        sample_rows=set([0,1,n//4,n//2,(3*n)//4,n-2,n-1])
        with rz.open(mm) as fh:
            for i,line in enumerate(fh):
                nrow+=1
                if line.count(b'\t')!=n-1:bad_cols+=1
                if i in sample_rows:
                    vals=[float(x) for x in line.rstrip().split(b'\t')]
                    if len(vals)!=n:bad_cols+=1
                    if abs(vals[i]-1)>1e-5:diag_errors+=1
                    sample_min=min(sample_min,min(vals));sample_max=max(sample_max,max(vals));sample_negative+=sum(v<0 for v in vals)
        rows.append({'cohort':b,'n_vars':n,'summary_order_match':ids==sids,'matrix_rows':nrow,'bad_column_rows':bad_cols,'sampled_diag_errors':diag_errors,'sampled_min_r':sample_min,'sampled_max_r':sample_max,'sampled_negative_cells':sample_negative,'signed_values_present':sample_negative>0,'status':'PASS' if ids==sids and nrow==n and bad_cols==0 and diag_errors==0 and sample_negative>0 else 'FAIL'})
with (a.out/'signed_ld_audit.tsv').open('w',newline='',encoding='utf-8') as fh:
    w=csv.DictWriter(fh,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
summary={'signed_zip':str(a.signed_zip.resolve()),'summary_zip':str(a.summary_zip.resolve()),'all_pass':all(x['status']=='PASS' for x in rows),'cohorts':rows}
json.dump(summary,(a.out/'signed_ld_audit.json').open('w',encoding='utf-8'),indent=2,ensure_ascii=False)
print('\n'.join(f"{x['cohort']} rows={x['matrix_rows']}/{x['n_vars']} bad_columns={x['bad_column_rows']} negatives={x['sampled_negative_cells']} status={x['status']}" for x in rows));print(f"SIGNED_LD_ZIP_AUDIT={'PASS' if summary['all_pass'] else 'FAIL'}")
