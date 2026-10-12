#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for tool in plink python; do command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 2; }; done

candidates="$V17_CODE_ROOT/config/candidate_svs.tsv"
conditioning="$V17_CODE_ROOT/config/conditioning_variants.tsv"
lw="$V15_OUT_ROOT/work/gvm/sample_lists/largewhite.keep"
work="$V17_OUT_ROOT/work/ld"
tables="$V17_OUT_ROOT/results/tables"
mkdir -p "$work" "$tables"
require_file "$candidates"; require_file "$conditioning"; require_file "$lw"

mapfile -t loci < <(
  awk -F $'\t' 'NR>1 && $1!="" {gsub(/\r/,"",$1); print $1}' "$candidates" |
    sort -u
)
if [[ "${#loci[@]}" -ne 3 ]]; then
  printf 'Expected 3 non-empty loci, observed %s:\n' "${#loci[@]}" >&2
  printf '  <%q>\n' "${loci[@]}" >&2
  exit 2
fi
for locus in "${loci[@]}"; do
  [[ -n "$locus" ]] || { echo 'Empty locus after manifest parsing' >&2; exit 2; }
  phased="$V15_OUT_ROOT/work/gvm/${locus}.reference.phased.vcf.gz"
  unphased="$V15_OUT_ROOT/work/gvm/${locus}.reference.unphased.vcf.gz"
  require_file "$phased"; require_file "$unphased"
  if gzip -t "$phased" 2>/dev/null; then ref="$phased"; else ref="$unphased"; fi
  plink --vcf "$ref" --double-id --allow-extra-chr --make-bed --out "$work/${locus}.GVM_all"
done
awk 'NF {print $1, $1}' "$lw" > "$work/largewhite.plink.keep"

regional_files=(); selected_files=(); summary_files=()
while IFS=$'\t' read -r locus chr sv_id sv_key svtype gene tissue prior expected; do
  [[ -n "$locus" ]] || continue
  prefix="$work/${locus}.${sv_id}"
  plink --bfile "$work/${locus}.GVM_all" \
    --ld-snp "$sv_id" --r2 --ld-window 999999 --ld-window-kb 10000 --ld-window-r2 0 \
    --out "${prefix}.GVM_all"
  plink --bfile "$work/${locus}.GVM_all" --keep "$work/largewhite.plink.keep" \
    --ld-snp "$sv_id" --r2 --ld-window 999999 --ld-window-kb 10000 --ld-window-r2 0 \
    --out "${prefix}.GVM_LargeWhite"
  regional="$tables/${locus}.${sv_id}.regional_LD.tsv"
  selected="$tables/${locus}.${sv_id}.credible_set_LD.tsv"
  summary="$tables/${locus}.${sv_id}.LD_summary.tsv"
  python "$V17_CODE_ROOT/scripts/summarize_ld.py" \
    --locus "$locus" --sv-id "$sv_id" \
    --ld-all "${prefix}.GVM_all.ld" --ld-largewhite "${prefix}.GVM_LargeWhite.ld" \
    --primary-cs "$V12_ROOT/tables/ST_V12_11_primary_credible_sets.tsv" \
    --duroc-cs "$V12_ROOT/tables/ST_V12_10_Duroc_credible_sets.tsv" \
    --conditioning "$conditioning" --out-all "$regional" \
    --out-selected "$selected" --out-summary "$summary"
  regional_files+=("$regional"); selected_files+=("$selected"); summary_files+=("$summary")
done < <(tail -n +2 "$candidates")

if [[ "${#summary_files[@]}" -ne 4 ]]; then
  printf 'Expected 4 SV LD summaries, observed %s\n' "${#summary_files[@]}" >&2
  exit 2
fi

python "$V17_CODE_ROOT/scripts/combine_tsv.py" --inputs "${regional_files[@]}" --out "$tables/ST_V17_02_regional_LD.tsv"
python "$V17_CODE_ROOT/scripts/combine_tsv.py" --inputs "${selected_files[@]}" --out "$tables/ST_V17_03_credible_set_LD.tsv"
python "$V17_CODE_ROOT/scripts/combine_tsv.py" --inputs "${summary_files[@]}" --out "$tables/ST_V17_02b_LD_summary.tsv"
echo "V17_LD_COMPLETE=$tables/ST_V17_02b_LD_summary.tsv"
