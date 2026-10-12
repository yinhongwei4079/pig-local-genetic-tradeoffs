#!/usr/bin/env python3
from __future__ import annotations
import argparse,gzip
from pathlib import Path
import numpy as np, pandas as pd

def parse_vcf(path, positions):
    opener=gzip.open if str(path).endswith('.gz') else open; samples=[]; found={}
    with opener(path,'rt') as f:
        for line in f:
            if line.startswith('#CHROM'): samples=line.rstrip().split('\t')[9:]
            elif line.startswith('#'): continue
            else:
                z=line.rstrip().split('\t'); pos=int(z[1])
                if pos not in positions: continue
                fmt=z[8].split(':'); gi=fmt.index('GT'); h=[]
                for cell in z[9:]:
                    gt=cell.split(':')[gi]
                    if '|' not in gt or '.' in gt: h.append((None,None))
                    else:
                        q=gt.split('|'); h.append((int(q[0]),int(q[1])))
                if pos in found: raise RuntimeError(f'duplicate position {pos}')
                found[pos]=dict(id=z[2],ref=z[3],alt=z[4],haps=h)
    return samples,found

def main():
    p=argparse.ArgumentParser(); p.add_argument('--locus',required=True); p.add_argument('--vcf',type=Path,required=True); p.add_argument('--anchors',type=Path,required=True); p.add_argument('--out-dosage',type=Path,required=True); p.add_argument('--out-counts',type=Path,required=True); p.add_argument('--out-audit',type=Path,required=True); a=p.parse_args()
    anc=pd.read_csv(a.anchors,sep='\t'); anc=anc.loc[anc.locus.eq(a.locus)].copy()
    if a.locus=='P1L0055': pair=anc.loc[anc.label.isin(['primary_shared_lead','duroc_shared_lead'])]
    else: pair=anc.loc[anc.label.str.startswith('primary_')]
    pair=pair.sort_values('pos').reset_index(drop=True)
    if len(pair)!=2: raise RuntimeError(f'{a.locus}: expected exactly two analysis anchors; got {len(pair)}')
    samples,found=parse_vcf(a.vcf,set(pair.pos.astype(int)))
    missing=set(pair.pos.astype(int))-set(found)
    if missing: raise RuntimeError(f'{a.locus}: anchors absent after phasing: {sorted(missing)}')
    rows=[]; hap_counts={}
    p1,p2=pair.pos.astype(int).tolist()
    for i,s in enumerate(samples):
        a1=found[p1]['haps'][i]; a2=found[p2]['haps'][i]
        rec={'IID':s,'locus':a.locus}
        if None in a1 or None in a2:
            rec['phase_complete']=False; rec['hap1']=rec['hap2']='NA'
        else:
            rec['phase_complete']=True; rec['hap1']=f'{a1[0]}-{a2[0]}'; rec['hap2']=f'{a1[1]}-{a2[1]}'
            for h in (rec['hap1'],rec['hap2']): hap_counts[h]=hap_counts.get(h,0)+1
        rows.append(rec)
    d=pd.DataFrame(rows); valid=d.phase_complete.sum()
    if valid < .95*len(d): raise RuntimeError(f'{a.locus}: phased anchor completeness below 95%: {valid}/{len(d)}')
    for h in ('0-0','0-1','1-0','1-1'): d[f'H_{h.replace("-","_")}']=(d.hap1.eq(h).astype(int)+d.hap2.eq(h).astype(int))
    total=2*valid
    counts=pd.DataFrame([{'locus':a.locus,'haplotype':h,'copies':hap_counts.get(h,0),'frequency':hap_counts.get(h,0)/total if total else np.nan,'testable':hap_counts.get(h,0)>=20 and hap_counts.get(h,0)/total>=.01} for h in ('0-0','0-1','1-0','1-1')])
    audit=pd.DataFrame([{'locus':a.locus,'anchor_order':1,'label':pair.iloc[0].label,'requested_id':pair.iloc[0].variant_id,'pos':p1,'observed_id':found[p1]['id'],'ref':found[p1]['ref'],'alt':found[p1]['alt'],'match':'unique_coordinate'}, {'locus':a.locus,'anchor_order':2,'label':pair.iloc[1].label,'requested_id':pair.iloc[1].variant_id,'pos':p2,'observed_id':found[p2]['id'],'ref':found[p2]['ref'],'alt':found[p2]['alt'],'match':'unique_coordinate'}])
    for x in (a.out_dosage,a.out_counts,a.out_audit): x.parent.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out_dosage,sep='\t',index=False); counts.to_csv(a.out_counts,sep='\t',index=False); audit.to_csv(a.out_audit,sep='\t',index=False)
    print(counts.to_string(index=False)); print(f'HAPLOTYPE_EXTRACTION_COMPLETE locus={a.locus} samples={len(d)}')
if __name__=='__main__': main()
