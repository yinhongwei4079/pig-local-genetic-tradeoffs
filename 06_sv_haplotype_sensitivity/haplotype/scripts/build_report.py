#!/usr/bin/env python3
from __future__ import annotations
import argparse, shutil
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from openpyxl import Workbook
from openpyxl.styles import Font,PatternFill

def truth(v): return str(v).strip().lower() in {'true','1','yes','pass'}
def main():
 p=argparse.ArgumentParser();p.add_argument('--out-root',type=Path,required=True);p.add_argument('--v15',type=Path,required=True);p.add_argument('--v16',type=Path,required=True);p.add_argument('--v17',type=Path,required=True);p.add_argument('--code',type=Path,required=True);a=p.parse_args(); t=a.out_root/'results/tables';m=a.out_root/'results/manuscript';q=a.out_root/'results/qc';m.mkdir(parents=True,exist_ok=True);q.mkdir(parents=True,exist_ok=True)
 omni=pd.read_csv(t/'ST_V18_02_Duroc_haplotype_omnibus.tsv',sep='\t');eff=pd.read_csv(t/'ST_V18_03_Duroc_haplotype_effects.tsv',sep='\t');inter=pd.read_csv(t/'ST_V18_04_anchor_interactions.tsv',sep='\t');freq=pd.read_csv(t/'ST_V18_06_population_haplotype_frequencies.tsv',sep='\t');met=pd.read_csv(t/'ST_V18_07_population_haplotype_metrics.tsv',sep='\t');rec=pd.read_csv(t/'ST_V18_08_public_recombination_map.tsv',sep='\t');hybrid=pd.read_csv(t/'ST_V18_08b_NSR_hybrid_context_summary.tsv',sep='\t')
 york_src=a.v15/'results/tables/ST_V15_01_Yorkshire_screen.tsv'; york=pd.read_csv(york_src,sep='\t');york.to_csv(t/'ST_V18_09_Yorkshire_directional_replication.tsv',sep='\t',index=False)
 svtabs=[]
 for version,path in [('v16',a.v16/'results/tables/ST_V16_06_Duroc_APBB3_SV_summary.tsv'),('v17',a.v17/'results/tables/ST_V17_07_Duroc_SV_summary.tsv')]:
  z=pd.read_csv(path,sep='\t');z.insert(0,'analysis_version',version);svtabs.append(z)
 sv=pd.concat(svtabs,ignore_index=True,sort=False);sv.to_csv(t/'ST_V18_10_prespecified_SV_negative_validation.tsv',sep='\t',index=False)
 # Standardized minimum detectable effect for a haplotype dosage under an additive approximation.
 c=pd.read_csv(t/'ST_V18_01_Duroc_haplotype_frequencies.tsv',sep='\t');ns=omni.loc[omni.scale.eq('raw'),['locus','n']].drop_duplicates();power=[];za=norm.ppf(1-.00625/2);zb=norm.ppf(.8)
 for r in c.merge(ns,on='locus').itertuples(index=False):
  f=float(r.frequency);v=2*f*(1-f);mde=(za+zb)/np.sqrt(r.n*v) if v>0 else np.nan
  power.append(dict(locus=r.locus,haplotype=r.haplotype,frequency=f,copies=r.copies,n=r.n,standardized_MDE_80pct_power=mde,alpha=.00625,model='additive_approximation'))
 power=pd.DataFrame(power);power.to_csv(t/'ST_V18_11_negative_result_power_bounds.tsv',sep='\t',index=False)
 rows=[]
 for locus in sorted(omni.locus.unique()):
  o=omni.loc[(omni.locus.eq(locus))&(omni.scale.eq('raw'))]; ii=inter.loc[(inter.locus.eq(locus))&(inter.scale.eq('raw'))&(inter.term.eq('anchor1_x_anchor2'))]
  yy=york.loc[york.locus.astype(str).eq(locus)] if 'locus' in york else pd.DataFrame()
  if len(yy):
   ystatus=str(yy.iloc[0].get('status','unknown'));ydir=truth(yy.iloc[0].get('direction_concordant',False));yboth=truth(yy.iloc[0].get('both_region_sig',yy.iloc[0].get('two_trait_regional_bonf_signal',False)))
  else: ystatus='not_available';ydir=False;yboth=False
  pm=met.loc[(met.locus.eq(locus))&(met.population.eq('GVM_LargeWhite'))]; rr=rec.loc[(rec.locus.eq(locus))&(rec.sex.eq('sex_averaged'))]
  hap_pass=len(o)==2 and bool((o.p<.00625).all()); i_pass=len(ii)>0 and bool((ii.p<.00625).any()); portable=len(pm)>0 and bool(pm.iloc[0].all_four_configurations_present)
  tier='A: independent directional + corrected haplotype support' if hap_pass and ydir and yboth else ('B: corrected Duroc haplotype support only' if hap_pass else ('C: directional independent support without corrected haplotype association' if ydir else 'D: architecture/negative-validation evidence'))
  hh=hybrid.loc[hybrid.locus.eq(locus)]
  rows.append(dict(locus=locus,duroc_haplotype_both_traits_bonf=hap_pass,duroc_interaction_any_bonf=i_pass,yorkshire_status=ystatus,yorkshire_direction_concordant=ydir,yorkshire_both_trait_regional_bonf=yboth,largewhite_four_haplotypes=portable,largewhite_vs_duroc_JSD=float(pm.iloc[0].JSD_vs_Duroc) if len(pm) else np.nan,sex_average_recombination_probability=float(rr.iloc[0].haldane_recombination_probability) if len(rr) else np.nan,NSR_F2_modal_hybrid_class=str(hh.iloc[0].modal_hybrid_class) if len(hh) else 'not_available',NSR_F2_recombination_event_count=int(hh.iloc[0].total_recombination_events) if len(hh) else 0,final_evidence_tier=tier,causal_claim_allowed=False))
 integ=pd.DataFrame(rows);integ.to_csv(t/'ST_V18_12_integrated_evidence_and_claims.tsv',sep='\t',index=False)
 nexts=pd.DataFrame([
  ['Matched independent individual cohort','Obtain genotype/haplotype plus signed BF and LP/LMP phenotypes; run the locked eight-test family','HIGH','Can upgrade replication and heterogeneity inference','NOT_PUBLICLY_AVAILABLE_IN_CURRENT_AUDIT'],
  ['Targeted functional validation','Genotype/edit the prioritized regulatory allele or haplotype and assay target-gene expression/adipogenesis/myogenesis','HIGH','Can upgrade mechanism from statistical to functional','REQUIRES_NEW_EXPERIMENT'],
  ['Pedigree recombination validation','Obtain sire-dam-offspring haplotypes and count crossovers across P1L0136/P1L0025','MEDIUM','Can validate breeding separability','REQUIRES_PEDIGREE_DATA'],
  ['Additional public SV screening','Do not continue','STOP','High risk of post-hoc selection; v16/v17 already define the negative boundary','STOP'],
  ['Additional single-cell datasets without genotype','Only use for cell-type context, not replication','LOW','May refine narrative but not establish causal variant','OPTIONAL']
 ],columns=['analysis','required_action','priority','value_for_JASB','decision']);nexts.to_csv(t/'ST_V18_13_post_v18_decision_table.tsv',sep='\t',index=False)
 # Workbook from all final tables.
 files=sorted(t.glob('ST_V18_*.tsv'));wb=Workbook();wb.remove(wb.active)
 for f in files:
  df=pd.read_csv(f,sep='\t');ws=wb.create_sheet(f.stem.replace('ST_V18_','V18_')[:31]);ws.freeze_panes='A2';ws.auto_filter.ref=f'A1:{chr(64+min(len(df.columns),26))}{max(len(df)+1,2)}'
  for j,col in enumerate(df.columns,1): c0=ws.cell(1,j,col);c0.font=Font(bold=True,color='FFFFFF');c0.fill=PatternFill('solid',fgColor='1F4E78')
  for row in df.itertuples(index=False,name=None):ws.append([None if pd.isna(x) else x for x in row])
  for col in ws.columns: ws.column_dimensions[col[0].column_letter].width=min(max(12,max(len(str(x.value or '')) for x in col)+2),45)
 workbook=a.out_root/'results/Project1_v18_haplotype_recombination_tables.xlsx';wb.save(workbook)
 primary=omni.loc[omni.scale.eq('raw')];npos=int((primary.p<.00625).sum());ntierA=int(integ.final_evidence_tier.str.startswith('A:').sum())
 methods=f'''# v18 Methods and Results insert (auto-generated)\n\n## Methods\nFour loci (P1L0136, P1L0025, P1L0022 and P1L0055) and their anchor pairs were frozen before analysis. Duroc genotypes were allele-audited against the GVM reference, phased with Beagle, and analysed using a LOCO mixed model with ten PCs and the chromosome-specific GRM. Two-trait raw-scale haplotype omnibus tests constituted the primary family (4 loci × 2 traits; Bonferroni alpha=0.00625). Rank inverse-normalised traits, anchor-by-anchor interactions, population haplotype frequencies and public recombination-map overlays were secondary. Haplotypes with frequency <1% or fewer than 20 copies were not assigned individual effects.\n\nPublic male, female and sex-averaged 1-Mb pig recombination maps were intersected with each anchor interval. We also intersected the four intervals with published 100-kb Large White–Min F2 breakpoint and hybrid-effect classifications. These external data provide region-level context, not BF/LMD/LMP replication. Map-derived probabilities describe historical recombination potential and were not interpreted as observed crossovers because the analysed panels were not pedigrees. Yorkshire signed summary evidence was carried forward without phenotype substitution. The five imputation-QC-passing SVs tested in v16/v17 were treated as a closed, prespecified negative-validation set; no further SV was screened.\n\n## Results\nThe locked primary family contained {len(primary)} tests, of which {npos} passed alpha=0.00625. The integrated evidence framework assigned {ntierA} loci to Tier A. Full effect estimates are in ST_V18_02–04, population portability in ST_V18_06–07, public recombination and F2 hybrid-context estimates in ST_V18_08/08a/08b, Yorkshire directional evidence in ST_V18_09, and the closed SV negative-validation set in ST_V18_10. The absence of a Tier-A assignment must not be rewritten as evidence of no biological effect; it indicates that the present public data do not jointly satisfy corrected independent directional and haplotype criteria.\n\n## Mandatory claim boundary\nHigh PP.H4, strong SV-eQTL evidence, imputation accuracy, haplotype presence, and local recombination potential are individually insufficient to claim a direct two-trait causal mechanism. Only the rule-based tier in ST_V18_12 may be used in the abstract or main conclusions.\n'''
 (m/'V18_METHODS_RESULTS_INSERT.md').write_text(methods,encoding='utf-8')
 decision=f'''# v18 JASB decision report\n\nPrimary tests passing Bonferroni: **{npos}/{len(primary)}**. Tier-A loci: **{ntierA}/4**.\n\nThis package closes public-data hypothesis generation. After v18, additional SV catalogue mining is not recommended. A material upgrade requires either (i) a new matched population with signed BF and LP/LMP effects, (ii) pedigree-resolved recombination data, or (iii) targeted functional validation. See ST_V18_13.\n''';(m/'V18_JASB_DECISION_REPORT.md').write_text(decision,encoding='utf-8')
 print(f'V18_REPORT_COMPLETE workbook={workbook} primary_pass={npos}/{len(primary)} tierA={ntierA}')
if __name__=='__main__':main()
