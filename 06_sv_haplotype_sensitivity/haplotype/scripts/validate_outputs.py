#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);a=p.parse_args();t=a.root/'results/tables';q=[]
def gate(name,ok,detail):q.append(dict(gate=name,status='PASS' if ok else 'FAIL',detail=str(detail)))
o=pd.read_csv(t/'ST_V18_02_Duroc_haplotype_omnibus.tsv',sep='\t');gate('locked_eight_primary_tests',len(o.loc[o.scale.eq('raw')])==8,len(o.loc[o.scale.eq('raw')]));gate('four_loci',o.locus.nunique()==4,o.locus.nunique())
s=pd.read_csv(t/'ST_V18_10_prespecified_SV_negative_validation.tsv',sep='\t');gate('closed_SV_validation_set',len(s)>=5,len(s))
r=pd.read_csv(t/'ST_V18_08_public_recombination_map.tsv',sep='\t');gate('three_maps_four_loci',len(r)==12,len(r));gate('claim_boundary_present',r.interpretation.eq('public_map_potential_not_observed_crossovers').all(),'historical potential only')
for f in ['Figure_V18_1_population_haplotype_frequencies.pdf','Figure_V18_2_Duroc_haplotype_effects.pdf','Figure_SV18_1_public_recombination_potential.pdf','Figure_SV18_2_locked_evidence_matrix.pdf','Figure_SV18_3_NSR_hybrid_context.pdf']:
 x=a.root/'results/figures'/f;gate(f,x.is_file() and x.stat().st_size>1000,x.stat().st_size if x.is_file() else 0)
out=pd.DataFrame(q);out.to_csv(a.root/'results/qc/v18_final_gates.tsv',sep='\t',index=False);print(out.to_string(index=False))
if (out.status!='PASS').any():raise SystemExit('V18_VALIDATION=FAIL')
print('V18_PIPELINE_COMPLETE')
