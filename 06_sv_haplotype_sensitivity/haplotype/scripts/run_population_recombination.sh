#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"; activate_project_env
work="$V18_OUT_ROOT/work/population"; tables="$V18_OUT_ROOT/results/tables"; mkdir -p "$work" "$tables"
tail -n +2 "$V18_CODE_ROOT/config/candidate_loci.tsv" | while IFS=$'\t' read -r locus chr trait1 trait2 direction role; do
 [[ -n "${locus//[[:space:]]/}" ]] || continue
 python "$V18_CODE_ROOT/scripts/population_haplotypes.py" --locus "$locus" --vcf "$V18_OUT_ROOT/work/phase/${locus}.GVM.phased.vcf.gz" --anchors "$V18_CODE_ROOT/config/anchor_variants.tsv" --largewhite-keep "$V15_OUT_ROOT/work/gvm/sample_lists/largewhite.keep" --duroc-counts "$V18_OUT_ROOT/work/haplotypes/${locus}.Duroc.haplotype_counts.tsv" --out-counts "$work/${locus}.population_haplotypes.tsv" --out-metrics "$work/${locus}.population_metrics.tsv"
done
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.population_haplotypes.tsv --out "$tables/ST_V18_06_population_haplotype_frequencies.tsv"
python "$V18_CODE_ROOT/scripts/combine_tables.py" --inputs "$work"/*.population_metrics.tsv --out "$tables/ST_V18_07_population_haplotype_metrics.tsv"
python "$V18_CODE_ROOT/scripts/recombination_overlay.py" --loci "$V18_CODE_ROOT/config/candidate_loci.tsv" --anchors "$V18_CODE_ROOT/config/anchor_variants.tsv" --male "$V18_CODE_ROOT/config/pig_recombination_male_1Mb.csv" --female "$V18_CODE_ROOT/config/pig_recombination_female_1Mb.csv" --average "$V18_CODE_ROOT/config/pig_recombination_sex_averaged_1Mb.csv" --out "$tables/ST_V18_08_public_recombination_map.tsv"
python "$V18_CODE_ROOT/scripts/hybrid_effect_overlay.py" --xlsx "$V18_CODE_ROOT/public_data/nwag322_Supplementary_Table.xlsx" --loci "$V18_CODE_ROOT/config/candidate_loci.tsv" --anchors "$V18_CODE_ROOT/config/anchor_variants.tsv" --out-windows "$tables/ST_V18_08a_NSR_hybrid_context_windows.tsv" --out-summary "$tables/ST_V18_08b_NSR_hybrid_context_summary.tsv"
echo "V18_POPULATION_RECOMBINATION_COMPLETE=$tables"
