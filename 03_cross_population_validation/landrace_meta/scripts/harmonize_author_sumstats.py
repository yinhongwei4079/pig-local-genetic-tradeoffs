#!/usr/bin/env python3
import argparse, json
from pathlib import Path
import pandas as pd
from v19lib import norm_chr, read_table, write_table

REQ=['CHR','BP','A1','A2','BETA','SE','P','N']
TRAIT_ALIASES={'BF':'BFT','BF100':'BFT','BACKFAT':'BFT','BACKFAT_THICKNESS':'BFT',
               'LEANPER':'LP','LEAN_PERCENT':'LP','LEAN_MEAT_PERCENTAGE':'LP','LMP':'LP',
               'LD':'LMD','LOIN_DEPTH':'LMD','LOIN_MUSCLE_DEPTH':'LMD'}

def main():
    p=argparse.ArgumentParser(); p.add_argument('--manifest',required=True); p.add_argument('--locked-loci',required=True)
    p.add_argument('--out-dir',required=True); p.add_argument('--required-build',default='Sscrofa11.1'); a=p.parse_args()
    man=pd.read_csv(a.manifest,sep='\t'); loci=pd.read_csv(a.locked_loci,sep='\t'); out=Path(a.out_dir); out.mkdir(parents=True,exist_ok=True)
    audits=[]
    for _,r in man.iterrows():
        path=Path(str(r.path).replace('AUTHOR_ROOT',str(Path(a.manifest).resolve().parent)))
        if not path.is_file() or path.stat().st_size==0:
            audits.append({'cohort':r.cohort,'trait':r.trait,'status':'WAITING_AUTHOR_DATA','detail':str(path)}); continue
        if str(r.build)!=a.required_build:
            audits.append({'cohort':r.cohort,'trait':r.trait,'status':'BLOCKED_BUILD_MISMATCH','detail':str(r.build)}); continue
        d=read_table(path); cmap=json.loads(r.column_map_json)
        d=d.rename(columns={v:k.upper() for k,v in cmap.items()})
        if 'SNP' not in d and {'CHR','BP'}.issubset(d): d['SNP']=d.CHR.astype(str)+'_'+d.BP.astype(str)
        miss=[x for x in REQ if x not in d]
        if miss:
            audits.append({'cohort':r.cohort,'trait':r.trait,'status':'BLOCKED_MISSING_COLUMNS','detail':','.join(miss)}); continue
        raw_trait=str(r.trait).strip().upper(); trait=TRAIT_ALIASES.get(raw_trait,raw_trait)
        valid_traits=set(loci.trait1.astype(str))|set(loci.trait2.astype(str))
        if trait not in valid_traits:
            audits.append({'cohort':r.cohort,'trait':r.trait,'status':'BLOCKED_UNKNOWN_TRAIT','detail':f'canonical={trait}'}); continue
        d['CHR']=d.CHR.map(norm_chr); d['BP']=pd.to_numeric(d.BP,errors='coerce')
        d['A1']=d.A1.astype(str).str.upper(); d['A2']=d.A2.astype(str).str.upper()
        for c in ['BETA','SE','P','N']: d[c]=pd.to_numeric(d[c],errors='coerce')
        d=d[d.BP.notna()&d.BETA.notna()&d.SE.gt(0)&d.P.between(0,1)&d.N.gt(0)].copy()
        d['cohort']=r.cohort; d['breed']=r.breed; d['trait']=trait; d['source_trait']=raw_trait; d['build']=r.build
        pieces=[]
        for _,l in loci.iterrows():
            if trait not in {str(l.trait1),str(l.trait2)}: continue
            x=d[(d.CHR==str(l.chr))&d.BP.between(l.start,l.end)].copy()
            if len(x): pieces.append(x.assign(locus=l.locus))
        z=pd.concat(pieces,ignore_index=True) if pieces else d.iloc[0:0].assign(locus=pd.Series(dtype=str))
        write_table(z,out/f'{r.cohort}.{trait}.locked.tsv.gz')
        audits.append({'cohort':r.cohort,'trait':r.trait,'status':'PASS' if len(z) else 'NO_VARIANTS_IN_LOCKED_WINDOWS','detail':len(z)})
    write_table(pd.DataFrame(audits),out/'harmonization_gate.tsv')
    print(pd.DataFrame(audits).to_string(index=False))

if __name__=='__main__': main()
