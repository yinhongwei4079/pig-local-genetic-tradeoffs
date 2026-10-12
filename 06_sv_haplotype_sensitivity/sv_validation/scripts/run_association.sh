#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
prep="$V13_OUT_ROOT/work/duroc_prepare"; pcs="$V13_OUT_ROOT/work/duroc_pcs"
work="$V16_OUT_ROOT/work/duroc_imputation"; tables="$V16_OUT_ROOT/results/tables"; qc="$V16_OUT_ROOT/results/qc"
require_file "$work/P1L0055.Duroc.imputed.vcf.gz"
require_file "$qc/duroc_APBB3_SV_imputation.tsv"
require_file "$prep/duroc_phenotypes.tsv"; require_file "$pcs/loco_chr2_pcs.tsv"; require_file "$pcs/loco_chr2_grm.npy"

python "$V16_CODE_ROOT/scripts/duroc_sv_lmm.py" \
  --imputed-vcf "$work/P1L0055.Duroc.imputed.vcf.gz" \
  --sv-id pp_chr2_141940037_DEL \
  --conditioning "$V16_CODE_ROOT/config/conditioning_variants.tsv" \
  --phenotypes "$prep/duroc_phenotypes.tsv" \
  --candidate-h5 "$prep/candidate_genotypes.h5" \
  --candidate-index "$prep/candidate_variant_index.tsv" \
  --pcs "$pcs/loco_chr2_pcs.tsv" --grm "$pcs/loco_chr2_grm.npy" \
  --sv-qc "$qc/duroc_APBB3_SV_imputation.tsv" \
  --out-association "$tables/ST_V16_04_Duroc_APBB3_SV_association.tsv" \
  --out-conditional "$tables/ST_V16_05_Duroc_APBB3_SV_conditional.tsv" \
  --out-summary "$tables/ST_V16_06_Duroc_APBB3_SV_summary.tsv"
echo "V16_ASSOCIATION_COMPLETE=$tables/ST_V16_06_Duroc_APBB3_SV_summary.tsv"
