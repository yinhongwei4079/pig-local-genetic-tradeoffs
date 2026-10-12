#!/usr/bin/env python3
import argparse, csv, hashlib, json, os
from pathlib import Path

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--code-root',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
    design=a.code_root/'config/preregistered_design.tsv'
    expected=(a.code_root/'config/design.sha256').read_text().strip().split()[0]
    observed=sha256(design)
    if observed!=expected: raise RuntimeError(f'PREREGISTRATION_HASH_MISMATCH expected={expected} observed={observed}')
    required=['analysis_unit','genome_build','analysis_start','analysis_end','candidate_gene_1','candidate_gene_2','new_candidate_rule']
    rows=list(csv.DictReader(design.open(encoding='utf-8'),delimiter='\t'))
    fields={r['field']:r for r in rows}
    missing=[x for x in required if x not in fields]
    if missing: raise RuntimeError(f'Missing locked fields: {missing}')
    if any(fields[x]['status']!='LOCKED' for x in fields): raise RuntimeError('Every preregistered field must be LOCKED')
    paths={k:os.environ.get(k,'') for k in ['SUHAI_ZIP','PIGGTEX_PERM_SQTL','PIGGTEX_GTF','PIGGTEX_SIG_SQTL','PIGGTEX_FINEMAP_SQTL','PIGGTEX_PSI','PIGGTEX_GENO','PIGGTEX_COVAR','PIGGTEX_META','V20_INTEGRATION']}
    audit=[]
    for k,p in paths.items():
        q=Path(p) if p else None
        audit.append({'resource':k,'path':p,'present':bool(q and q.exists()),'bytes':q.stat().st_size if q and q.exists() and q.is_file() else ''})
    with (a.out/'preflight_resources.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=audit[0].keys(),delimiter='\t');w.writeheader();w.writerows(audit)
    public_ready=all(next(x for x in audit if x['resource']==k)['present'] for k in ['SUHAI_ZIP','PIGGTEX_PERM_SQTL','PIGGTEX_GTF'])
    report={'design_sha256':observed,'design_lock':'PASS','minimal_public_stage_ready':public_ready,'resources':audit}
    (a.out/'preflight.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    if not public_ready: raise RuntimeError('Minimal public inputs missing; run download_public_data.sh or upload seed data')
    print(f'V21_PREFLIGHT=PASS design={observed} public_ready={public_ready}')
if __name__=='__main__': main()

