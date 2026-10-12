#!/usr/bin/env python3
import argparse,csv,glob,re
from pathlib import Path

def pick_assoc(d,trait):
    fs=list(d.glob(f'{trait}*.glm.linear'))+list(d.glob(f'{trait}*.glm.linear.hybrid'))
    if len(fs)!=1:raise RuntimeError(f'{trait}: expected one PLINK association file, found {fs}')
    return fs[0]
def num(x):
    try:return float(x)
    except:return float('nan')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--assoc-dir',type=Path,required=True);ap.add_argument('--bim',type=Path,required=True);ap.add_argument('--out-dir',type=Path,required=True);a=ap.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    frozen=[97600601,97570736,97595573]; rows=[]; lookup=[]
    for trait in ['NR','CL']:
        with pick_assoc(a.assoc_dir,trait).open() as f:data=list(csv.DictReader(f,delimiter='\t'))
        data=[r for r in data if r.get('TEST','ADD')=='ADD' and r.get('P','NA') not in {'NA',''}]
        if not data:raise RuntimeError(f'{trait}: no ADD association rows')
        alpha=0.05/len(data);lead=min(data,key=lambda r:num(r['P']));lbp=int(lead['POS'])
        exact=[]
        for bp in frozen:
            z=[r for r in data if int(r['POS'])==bp]
            lookup.append({'trait':trait,'target_bp':bp,'present':len(z)==1,'variant_id':z[0].get('ID','') if len(z)==1 else '','beta':z[0].get('BETA','') if len(z)==1 else '','p':z[0].get('P','') if len(z)==1 else '','status':'PASS' if len(z)==1 else ('AMBIGUOUS' if len(z)>1 else 'NOT_TESTABLE')})
            exact.extend(z)
        nearest=min(abs(lbp-bp) for bp in frozen)
        region_sig=num(lead['P'])<alpha
        component_aligned=region_sig and nearest<=250000
        rows.append({'dataset':'Suhai_513','trait':trait,'n_variants':len(data),'regional_alpha':alpha,'lead_id':lead.get('ID',''),'lead_bp':lbp,'lead_beta':lead.get('BETA',''),'lead_p':lead.get('P',''),'lead_distance_to_nearest_frozen_bp':nearest,'regional_significant':region_sig,'component_aligned_250kb':component_aligned,'status':'PASS' if region_sig else 'FAIL'})
    def write(p,rr):
        with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rr[0].keys(),delimiter='\t');w.writeheader();w.writerows(rr)
    write(a.out_dir/'Suhai_preregistered_summary.tsv',rows);write(a.out_dir/'Suhai_frozen_coordinate_lookup.tsv',lookup)
    print('SUHAI_SUMMARY=PASS '+ ' '.join(f"{r['trait']}:{r['status']}" for r in rows))
if __name__=='__main__':main()
