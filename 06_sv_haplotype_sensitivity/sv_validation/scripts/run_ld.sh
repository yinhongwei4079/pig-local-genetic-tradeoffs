#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for tool in bcftools plink python; do command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 2; }; done

ref="$V15_OUT_ROOT/work/gvm/P1L0055.reference.phased.vcf.gz"
lw="$V15_OUT_ROOT/work/gvm/sample_lists/largewhite.keep"
require_file "$ref"; require_file "$lw"
work="$V16_OUT_ROOT/work/ld"; tables="$V16_OUT_ROOT/results/tables"
mkdir -p "$work" "$tables"

plink --vcf "$ref" --double-id --allow-extra-chr --make-bed --out "$work/P1L0055.GVM_all"
awk 'NF {print $1, $1}' "$lw" > "$work/largewhite.plink.keep"

plink --bfile "$work/P1L0055.GVM_all" \
  --ld-snp pp_chr2_141940037_DEL --r2 \
  --ld-window 999999 --ld-window-kb 10000 --ld-window-r2 0 \
  --out "$work/APBB3_SV.GVM_all"

plink --bfile "$work/P1L0055.GVM_all" --keep "$work/largewhite.plink.keep" \
  --ld-snp pp_chr2_141940037_DEL --r2 \
  --ld-window 999999 --ld-window-kb 10000 --ld-window-r2 0 \
  --out "$work/APBB3_SV.GVM_LargeWhite"

python "$V16_CODE_ROOT/scripts/summarize_ld.py" \
  --ld-all "$work/APBB3_SV.GVM_all.ld" \
  --ld-largewhite "$work/APBB3_SV.GVM_LargeWhite.ld" \
  --primary-cs "$V12_ROOT/tables/ST_V12_11_primary_credible_sets.tsv" \
  --duroc-cs "$V12_ROOT/tables/ST_V12_10_Duroc_credible_sets.tsv" \
  --conditioning "$V16_CODE_ROOT/config/conditioning_variants.tsv" \
  --out-all "$tables/ST_V16_01_APBB3_SV_regional_LD.tsv" \
  --out-selected "$tables/ST_V16_02_APBB3_SV_credible_set_LD.tsv" \
  --out-summary "$tables/ST_V16_03_APBB3_SV_LD_summary.tsv"

echo "V16_LD_COMPLETE=$tables/ST_V16_03_APBB3_SV_LD_summary.tsv"

