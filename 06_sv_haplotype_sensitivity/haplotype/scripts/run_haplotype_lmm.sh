#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"; activate_project_env
work="$V18_OUT_ROOT/work/haplotypes"; tables="$V18_OUT_ROOT/results/tables"; qc="$V18_OUT_ROOT/results/qc"; mkdir -p "$work" "$tables" "$qc"
effects=(); omnibus=(); interactions=(); architectures=(); counts=(); audits=()
tail -n +2 "$V18_CODE_ROOT/config/candidate_loci.tsv" | while IFS=$'\t' read -r locus chr trait1 trait2 direction role; do
  [[ -n "${locus//[[:space:]]/}" ]] || continue
  vcf="$V18_OUT_ROOT/work/phase/${locus}.Duroc.phased.vcf.gz"; require_file "$vcf"
  python "$V18_CODE_ROOT/scripts/extract_haplotypes.py" --locus "$locus" --vcf "$vcf" --anchors "$V18_CODE_ROOT/config/anchor_variants.tsv" --out-dosage "$work/${locus}.Duroc.haplotype_dosage.tsv" --out-counts "$work/${locus}.Duroc.haplotype_counts.tsv" --out-audit "$qc/${locus}.anchor_phase_audit.tsv"
  python "$V18_CODE_ROOT/scripts/haplotype_lmm.py" --locus "$locus" --trait1 "$trait1" --trait2 "$trait2" --dosage "$work/${locus}.Duroc.haplotype_dosage.tsv" --counts "$work/${locus}.Duroc.haplotype_counts.tsv" --phenotypes "$V13_OUT_ROOT/work/duroc_prepare/duroc_phenotypes.tsv" --pcs "$V13_OUT_ROOT/work/duroc_pcs/loco_chr${chr}_pcs.tsv" --grm "$V13_OUT_ROOT/work/duroc_pcs/loco_chr${chr}_grm.npy" --out-effects "$work/${locus}.haplotype_effects.tsv" --out-omnibus "$work/${locus}.haplotype_omnibus.tsv" --out-interaction "$work/${locus}.anchor_interaction.tsv" --out-architecture "$work/${locus}.allele_orientation.tsv"
done
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.Duroc.haplotype_counts.tsv --out "$tables/ST_V18_01_Duroc_haplotype_frequencies.tsv"
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.haplotype_omnibus.tsv --out "$tables/ST_V18_02_Duroc_haplotype_omnibus.tsv"
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.haplotype_effects.tsv --out "$tables/ST_V18_03_Duroc_haplotype_effects.tsv"
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.anchor_interaction.tsv --out "$tables/ST_V18_04_anchor_interactions.tsv"
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.allele_orientation.tsv --out "$tables/ST_V18_05_exploratory_allele_orientation.tsv"
echo "V18_HAPLOTYPE_LMM_COMPLETE=$tables"
