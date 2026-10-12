#!/usr/bin/env python3
import argparse,csv,json
from pathlib import Path

TOKENS={'','REPLACE','REPLACE_IF_RECEIVED','NA','N/A'}
def exists(v,prefix=False):
    if v in TOKENS:return False
    p=Path(v)
    if prefix:return all(Path(v+s).exists() for s in ['.bed','.bim','.fam']) or all(Path(v+s).exists() for s in ['.pgen','.pvar','.psam'])
    return p.exists() and p.stat().st_size>0
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--manifest',type=Path,required=True);ap.add_argument('--kind',choices=['pietrain','four_population'],required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    rows=list(csv.DictReader(a.manifest.open(encoding='utf-8'),delimiter='\t')); audit=[]
    for r in rows:
        g=exists(r.get('genotype_prefix',''),True); p=exists(r.get('phenotype_tsv',''))
        if a.kind=='pietrain': s=exists(r.get('summary_BFT','')) and exists(r.get('summary_LMD',''))
        else: s=exists(r.get('summary_directory',''))
        ready=(g and p) or s
        audit.append({'cohort':r.get('cohort',''),'individual_genotype':g,'individual_phenotype':p,'summary_ready':s,'stage_ready':ready,'status':'READY' if ready else 'WAITING_FOR_AUTHOR_DATA'})
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=audit[0].keys(),delimiter='\t');w.writeheader();w.writerows(audit)
    print(json.dumps({'kind':a.kind,'cohorts':len(audit),'ready':sum(x['stage_ready'] for x in audit),'status':'PASS_AUDIT'},ensure_ascii=False))
if __name__=='__main__':main()

