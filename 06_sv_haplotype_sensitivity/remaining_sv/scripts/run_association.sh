#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
candidates="$V17_CODE_ROOT/config/candidate_svs.tsv"
conditioning="$V17_CODE_ROOT/config/conditioning_variants.tsv"
prep="$V13_OUT_ROOT/work/duroc_prepare"
pcsroot="$V13_OUT_ROOT/work/duroc_pcs"
work="$V17_OUT_ROOT/work/duroc_imputation"
tables="$V17_OUT_ROOT/results/tables"
qc="$V17_OUT_ROOT/results/qc"

require_file "$tables/ST_V17_04_Duroc_SV_imputation_QC.tsv"
assoc_files=(); cond_files=(); summary_files=()
mapfile -t loci < <(
  awk -F $'\t' 'NR>1 && $1!="" {gsub(/\r/,"",$1); gsub(/\r/,"",$2); print $1"\t"$2}' "$candidates" |
    sort -u
)
if [[ "${#loci[@]}" -ne 3 ]]; then
  printf 'Expected 3 non-empty locus/chromosome pairs, observed %s:\n' "${#loci[@]}" >&2
  printf '  <%q>\n' "${loci[@]}" >&2
  exit 2
fi
for item in "${loci[@]}"; do
  locus="${item%%$'\t'*}"; chr="${item##*$'\t'}"
  if [[ -z "$locus" || -z "$chr" || "$locus" == "$item" ]]; then
    printf 'Invalid locus/chromosome record: <%q>\n' "$item" >&2
    exit 2
  fi
  require_file "$work/${locus}.Duroc.imputed.vcf.gz"
  require_file "$pcsroot/loco_chr${chr}_pcs.tsv"
  require_file "$pcsroot/loco_chr${chr}_grm.npy"
  assoc="$tables/${locus}.Duroc_SV_association.tsv"
  cond="$tables/${locus}.Duroc_SV_conditional.tsv"
  summary="$tables/${locus}.Duroc_SV_summary.tsv"
  python "$V17_CODE_ROOT/scripts/duroc_multi_sv_lmm.py" \
    --locus "$locus" --chr "$chr" --imputed-vcf "$work/${locus}.Duroc.imputed.vcf.gz" \
    --candidates "$candidates" --conditioning "$conditioning" \
    --phenotypes "$prep/duroc_phenotypes.tsv" \
    --candidate-h5 "$prep/candidate_genotypes.h5" --candidate-index "$prep/candidate_variant_index.tsv" \
    --pcs "$pcsroot/loco_chr${chr}_pcs.tsv" --grm "$pcsroot/loco_chr${chr}_grm.npy" \
    --sv-qc "$tables/ST_V17_04_Duroc_SV_imputation_QC.tsv" \
    --out-association "$assoc" --out-conditional "$cond" --out-summary "$summary"
  assoc_files+=("$assoc"); cond_files+=("$cond"); summary_files+=("$summary")
done
if [[ "${#summary_files[@]}" -ne 3 ]]; then
  printf 'Expected 3 locus summary files, observed %s\n' "${#summary_files[@]}" >&2
  exit 2
fi
python "$V17_CODE_ROOT/scripts/combine_tsv.py" --inputs "${assoc_files[@]}" --out "$tables/ST_V17_05_Duroc_SV_association.tsv"
python "$V17_CODE_ROOT/scripts/combine_tsv.py" --inputs "${cond_files[@]}" --out "$tables/ST_V17_06_Duroc_SV_conditional.tsv"
python "$V17_CODE_ROOT/scripts/combine_tsv.py" --inputs "${summary_files[@]}" --out "$tables/ST_V17_07_Duroc_SV_summary.tsv"
echo "V17_ASSOCIATION_COMPLETE=$tables/ST_V17_07_Duroc_SV_summary.tsv"
