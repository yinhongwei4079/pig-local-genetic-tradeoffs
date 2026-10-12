#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for tool in bcftools bgzip tabix java python gzip; do
  command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 2; }
done
require_file "$BEAGLE_JAR"

candidates="$V17_CODE_ROOT/config/candidate_svs.tsv"
prep="$V13_OUT_ROOT/work/duroc_prepare"
work="$V17_OUT_ROOT/work/duroc_imputation"
qc="$V17_OUT_ROOT/results/qc"
tables="$V17_OUT_ROOT/results/tables"
mkdir -p "$work" "$qc" "$tables"
require_file "$candidates"
require_file "$prep/candidate_genotypes.h5"
require_file "$prep/candidate_variant_index.tsv"

mapfile -t loci < <(
  awk -F $'\t' 'NR>1 && $1!="" {gsub(/\r/,"",$1); gsub(/\r/,"",$2); print $1"\t"$2}' "$candidates" |
    sort -u
)
if [[ "${#loci[@]}" -ne 3 ]]; then
  printf 'Expected 3 non-empty locus/chromosome pairs, observed %s:\n' "${#loci[@]}" >&2
  printf '  <%q>\n' "${loci[@]}" >&2
  exit 2
fi
qc_files=()
for item in "${loci[@]}"; do
  locus="${item%%$'\t'*}"
  chr="${item##*$'\t'}"
  if [[ -z "$locus" || -z "$chr" || "$locus" == "$item" ]]; then
    printf 'Invalid locus/chromosome record: <%q>\n' "$item" >&2
    exit 2
  fi
  original_ref="$V15_OUT_ROOT/work/gvm/${locus}.reference.phased.vcf.gz"
  unphased_ref="$V15_OUT_ROOT/work/gvm/${locus}.reference.unphased.vcf.gz"
  require_file "$original_ref"
  require_file "$unphased_ref"

  if gzip -t "$original_ref" 2>/dev/null; then
    ref="$original_ref"
    ref_status="ORIGINAL_BGZF_PASS"
  else
    echo "$locus phased reference failed gzip integrity; rebuilding" >&2
    java -jar "$BEAGLE_JAR" gt="$unphased_ref" out="$work/${locus}.reference.repaired" nthreads="$THREADS"
    tabix -f -p vcf "$work/${locus}.reference.repaired.vcf.gz"
    gzip -t "$work/${locus}.reference.repaired.vcf.gz"
    ref="$work/${locus}.reference.repaired.vcf.gz"
    ref_status="REPAIRED_FROM_UNPHASED"
  fi
  printf 'locus\tmetric\tvalue\n%s\treference_integrity\t%s\n%s\treference_used\t%s\n' \
    "$locus" "$ref_status" "$locus" "$ref" > "$qc/${locus}.reference_integrity.tsv"

  python "$V17_CODE_ROOT/scripts/build_reference_sites.py" \
    --vcf "$ref" --out "$work/${locus}.reference.sites.tsv"
  python "$V17_CODE_ROOT/scripts/prepare_duroc_target.py" \
    --candidate-h5 "$prep/candidate_genotypes.h5" \
    --candidate-index "$prep/candidate_variant_index.tsv" \
    --reference-sites "$work/${locus}.reference.sites.tsv" \
    --locus "$locus" --chr "$chr" \
    --out-vcf "$work/${locus}.Duroc.target.vcf" \
    --out-qc "$qc/${locus}.duroc_h5_allele_orientation.tsv" \
    --out-map "$qc/${locus}.duroc_gvm_marker_alignment.tsv"
  bgzip -f "$work/${locus}.Duroc.target.vcf"
  tabix -f -p vcf "$work/${locus}.Duroc.target.vcf.gz"

  bcftools query -l "$ref" | sort -u > "$work/${locus}.reference.samples"
  bcftools query -l "$work/${locus}.Duroc.target.vcf.gz" | sort -u > "$work/${locus}.duroc.samples"
  comm -12 "$work/${locus}.reference.samples" "$work/${locus}.duroc.samples" > "$work/${locus}.sample_overlap.txt"
  overlap_n="$(awk 'NF {n++} END {print n+0}' "$work/${locus}.sample_overlap.txt")"
  if [[ "$overlap_n" -gt 0 ]]; then
    bcftools view -S ^"$work/${locus}.sample_overlap.txt" -Oz -o "$work/${locus}.reference.no_Duroc.vcf.gz" "$ref"
    tabix -f -p vcf "$work/${locus}.reference.no_Duroc.vcf.gz"
    analysis_ref="$work/${locus}.reference.no_Duroc.vcf.gz"
  else
    analysis_ref="$ref"
  fi
  printf 'locus\tmetric\tvalue\n%s\tDuroc_reference_sample_overlap\t%s\n%s\tanalysis_reference\t%s\n' \
    "$locus" "$overlap_n" "$locus" "$analysis_ref" > "$qc/${locus}.duroc_reference_overlap.tsv"

  java -jar "$BEAGLE_JAR" \
    gt="$work/${locus}.Duroc.target.vcf.gz" ref="$analysis_ref" \
    out="$work/${locus}.Duroc.imputed" nthreads="$THREADS"
  tabix -f -p vcf "$work/${locus}.Duroc.imputed.vcf.gz"

  while IFS=$'\t' read -r row_locus row_chr sv_id rest; do
    [[ -n "$row_locus" ]] || continue
    [[ "$row_locus" == "$locus" ]] || continue
    safe="${sv_id//[^A-Za-z0-9_.-]/_}"
    python "$V17_CODE_ROOT/scripts/extract_imputed_sv.py" \
      --vcf "$work/${locus}.Duroc.imputed.vcf.gz" --sv-id "$sv_id" \
      --out-dosage "$work/${safe}.Duroc.dosage.tsv" \
      --out-qc "$qc/${safe}.Duroc.imputation.tsv"
    qc_files+=("$qc/${safe}.Duroc.imputation.tsv")
  done < <(tail -n +2 "$candidates")
done

if [[ "${#qc_files[@]}" -ne 4 ]]; then
  printf 'Expected 4 SV imputation QC files, observed %s\n' "${#qc_files[@]}" >&2
  exit 2
fi

python "$V17_CODE_ROOT/scripts/combine_tsv.py" \
  --inputs "${qc_files[@]}" --out "$tables/ST_V17_04_Duroc_SV_imputation_QC.tsv"
echo "V17_DUROC_IMPUTATION_COMPLETE=$tables/ST_V17_04_Duroc_SV_imputation_QC.tsv"
