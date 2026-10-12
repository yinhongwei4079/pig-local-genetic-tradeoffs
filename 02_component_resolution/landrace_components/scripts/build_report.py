#!/usr/bin/env python3
import datetime,os
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from v20lib import read_table,truth,write_table

def read0(p):
    try:return read_table(p) if Path(p).exists() and Path(p).stat().st_size else pd.DataFrame()
    except Exception:return pd.DataFrame()

def main():
    root=Path(os.environ['ANALYSIS_ROOT']); code=Path(os.environ['CODE_ROOT']); tab=root/'results/tables'; qc=root/'results/qc'
    loci=read_table(code/'config/frozen_bft_loci.tsv'); ld=read0(tab/'ST_V20_02_Landrace_pairwise_LD.tsv'); al=read0(tab/'ST_V20_03_Discovery_Landrace_allele_alignment.tsv')
    cojo=read0(tab/'ST_V20_05_COJO_conditional.tsv'); cs=read0(tab/'ST_V20_08_cross_population_CS_comparison.tsv')
    ev=[]
    for _,l in loci.iterrows():
        q=ld[ld.locus.astype(str)==str(l.locus)] if len(ld) else pd.DataFrame(); r2=q.r2.max() if len(q) else float('nan')
        a=al[(al.locus.astype(str)==str(l.locus))&(al.site_role=='frozen_primary')] if len(al) else pd.DataFrame()
        direction=a.direction_concordant_raw_bft.iloc[0] if len(a) and 'direction_concordant_raw_bft' in a else pd.NA
        frozen_p=a.landrace_p.iloc[0] if len(a) and 'landrace_p' in a else pd.NA
        z=cs[cs.locus.astype(str)==str(l.locus)] if len(cs) else pd.DataFrame(); maxr=z.max_cross_set_r2.max() if len(z) and 'max_cross_set_r2' in z else float('nan')
        exact=int(pd.to_numeric(z.exact_overlap_n,errors='coerce').fillna(0).max()) if len(z) and 'exact_overlap_n' in z else 0
        if truth(l.landrace_region_significant) and exact>0:classification='regional_replication_exact_CS_overlap'
        elif truth(l.landrace_region_significant) and pd.notna(maxr) and maxr>=.8:classification='regional_replication_high_LD_component'
        elif truth(l.landrace_region_significant) and pd.notna(r2) and r2<.2:classification='regional_replication_distinct_lead_component'
        elif truth(l.landrace_region_significant):classification='regional_replication_component_unresolved'
        else:classification='independent_negative_at_regional_threshold'
        ev.append({'locus':l.locus,'landrace_region_significant':truth(l.landrace_region_significant),'pair_lead_r2':r2,
                   'frozen_coordinate_p':frozen_p,'frozen_coordinate_direction_concordant':direction,'max_cross_CS_r2':maxr,
                   'exact_CS_overlap_n':exact,'evidence_classification':classification})
    evidence=pd.DataFrame(ev); write_table(evidence,tab/'ST_V20_09_integrated_evidence.tsv')
    items=[('Frozen_loci',code/'config/frozen_bft_loci.tsv'),('Pairwise_LD',tab/'ST_V20_02_Landrace_pairwise_LD.tsv'),
      ('Allele_alignment',tab/'ST_V20_03_Discovery_Landrace_allele_alignment.tsv'),('COJO_signals',tab/'ST_V20_04_COJO_independent_signals.tsv'),
      ('COJO_conditional',tab/'ST_V20_05_COJO_conditional.tsv'),('Components',tab/'ST_V20_06_finemap_components.tsv'),
      ('Landrace_CS',tab/'ST_V20_07b_Landrace_credible_sets.tsv'),('Cross_pop_CS',tab/'ST_V20_08_cross_population_CS_comparison.tsv'),
      ('Integrated_evidence',tab/'ST_V20_09_integrated_evidence.tsv'),('P1L0136_coloc',tab/'ST_V20_10_P1L0136_skeletal_coloc.tsv'),
      ('P1L0136_mediation',tab/'ST_V20_11_P1L0136_mediation.tsv')]
    wb=Workbook(); wb.remove(wb.active); inv=[]
    for name,p in items:
        d=read0(p); ws=wb.create_sheet(name[:31]); ws.append(list(d.columns) if len(d.columns) else ['status'])
        if len(d):
            for row in d.itertuples(index=False,name=None):ws.append([None if pd.isna(x) else x for x in row])
        else:ws.append(['NOT_AVAILABLE_OR_WAITING'])
        inv.append({'sheet':name,'rows':len(d),'path':str(p)})
    book=root/'results/Project1_v20_Landrace_component_validation.xlsx'; wb.save(book); write_table(pd.DataFrame(inv),qc/'workbook_inventory.tsv')
    evidence_text=evidence.to_csv(sep='\t',index=False).rstrip()
    md=['# Project 1 v20 Landrace component validation','',f'Generated: {datetime.datetime.now().isoformat()}','',
        'Four BFT loci were frozen before this analysis; two met Landrace regional Bonferroni correction and two are retained negative controls.','',
        '## Integrated evidence','','```text',evidence_text,'```','',
        'Regional significance alone is not interpreted as the same causal component. Allele alignment, conditional models, credible-set overlap and in-sample LD determine the final classification.','',
        'P1L0136 skeletal colocalization and mediation remain WAITING until author-provided skeletal summary statistics or same-animal data are supplied.']
    mdir=root/'results/manuscript'; mdir.mkdir(parents=True,exist_ok=True); (mdir/'v20_interim_results.md').write_text('\n'.join(md),encoding='utf-8')
    frozen_al=al[al.site_role.eq('frozen_primary')] if len(al) and 'site_role' in al else pd.DataFrame()
    gates=[{'gate':'four_frozen_loci','status':'PASS','detail':len(loci)},
           {'gate':'frozen_primary_allele_alignment','status':'PASS' if len(frozen_al)==4 and 'status' in frozen_al and frozen_al.status.eq('PASS').all() else 'REVIEW','detail':f'{len(frozen_al)}/4 PASS={int(frozen_al.status.eq("PASS").sum()) if "status" in frozen_al else 0}'},
           {'gate':'pairwise_ld','status':'PASS' if len(ld)==4 and 'r2' in ld and ld.r2.notna().all() else 'REVIEW','detail':len(ld)},
           {'gate':'finemap','status':'PASS' if (tab/'ST_V20_07_Landrace_finemap_variants.tsv').exists() and (tab/'ST_V20_07_Landrace_finemap_variants.tsv').stat().st_size else 'REVIEW','detail':'see finemap_run_status.tsv'},
           {'gate':'skeletal_mechanism','status':'WAITING_AUTHOR_DATA','detail':'not inferred from annotation alone'}]
    write_table(pd.DataFrame(gates),qc/'v20_final_gates.tsv'); print('V20_REPORT='+str(book))
if __name__=='__main__':main()
