#!/usr/bin/env python3
import argparse,csv,math
from pathlib import Path

REQ={'CHR','BP','SNP','EA','OA','BETA','SE','P','N'}
def load(p):
    with p.open(encoding='utf-8') as f:r=list(csv.DictReader(f,delimiter='\t'))
    if not r or not REQ.issubset(r[0]):raise RuntimeError(f'{p}: required columns {sorted(REQ)}')
    return [x for x in r if str(x['CHR']).replace('chr','')=='7' and 95500001<=int(x['BP'])<=99500000]
def key(r):return (int(r['BP']),frozenset([r['EA'].upper(),r['OA'].upper()]))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--manifest',type=Path,required=True);ap.add_argument('--out-dir',type=Path,required=True);a=ap.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    with a.manifest.open(encoding='utf-8') as f:man=list(csv.DictReader(f,delimiter='\t'))
    summary=[];pairs=[]
    for m in man:
        if not Path(m['summary_BFT']).exists() or not Path(m['summary_LMD']).exists():continue
        b=load(Path(m['summary_BFT']));l=load(Path(m['summary_LMD']));ld={key(r):r for r in l};common=0;directional=0;strong=0
        for x in b:
            y=ld.get(key(x));
            if not y:continue
            common+=1; bb=float(x['BETA']); bl=float(y['BETA'])
            if x['EA'].upper()!=y['EA'].upper():bl=-bl
            concordant_raw=bb*bl>0
            nominal=concordant_raw and float(x['P'])<0.05 and float(y['P'])<0.05
            regional=nominal and (float(x['P'])<0.05/max(1,len(b)) or float(y['P'])<0.05/max(1,len(l)))
            directional+=nominal;strong+=regional
            pairs.append({'cohort':m['cohort'],'BP':x['BP'],'SNP_BFT':x['SNP'],'SNP_LMD':y['SNP'],'EA_aligned':x['EA'],'BETA_BFT_raw':bb,'P_BFT':x['P'],'BETA_LMD_raw_aligned':bl,'P_LMD':y['P'],'raw_beta_product':bb*bl,'expected_raw_same_sign':concordant_raw,'both_nominal':nominal,'regional_directional':regional})
        summary.append({'cohort':m['cohort'],'common_variants':common,'directional_both_nominal':directional,'directional_one_regional':strong,'status':'PASS' if strong else 'FAIL'})
    if not summary:raise RuntimeError('No Pietrain summary pair was available')
    def write(p,rows):
        with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
    write(a.out_dir/'Pietrain_preregistered_summary.tsv',summary);write(a.out_dir/'Pietrain_aligned_BFT_LMD.tsv',pairs)
    print(f'PIETRAIN_SUMMARY_COMPLETE cohorts={len(summary)} passed={sum(x["status"]=="PASS" for x in summary)}')
if __name__=='__main__':main()

