#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for tool in bcftools bgzip tabix java python; do command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 2; }; done
require_file "$BEAGLE_JAR"

original_ref="$V15_OUT_ROOT/work/gvm/P1L0055.reference.phased.vcf.gz"
unphased_ref="$V15_OUT_ROOT/work/gvm/P1L0055.reference.unphased.vcf.gz"
prep="$V13_OUT_ROOT/work/duroc_prepare"
work="$V16_OUT_ROOT/work/duroc_imputation"
qc="$V16_OUT_ROOT/results/qc"
mkdir -p "$work" "$qc"
require_file "$original_ref"; require_file "$unphased_ref"
require_file "$prep/candidate_genotypes.h5"; require_file "$prep/candidate_variant_index.tsv"

if gzip -t "$original_ref" 2>/dev/null; then
  ref="$original_ref"
  ref_status="ORIGINAL_BGZF_PASS"
else
  echo "Original phased reference failed gzip integrity; rebuilding from unphased reference" >&2
  java -jar "$BEAGLE_JAR" gt="$unphased_ref" out="$work/P1L0055.reference.repaired" nthreads="$THREADS"
  tabix -f -p vcf "$work/P1L0055.reference.repaired.vcf.gz"
  gzip -t "$work/P1L0055.reference.repaired.vcf.gz"
  ref="$work/P1L0055.reference.repaired.vcf.gz"
  ref_status="REPAIRED_FROM_UNPHASED"
fi
printf 'metric\tvalue\nreference_integrity\t%s\nreference_used\t%s\n' "$ref_status" "$ref" > "$qc/gvm_reference_integrity.tsv"

python "$V16_CODE_ROOT/scripts/build_reference_sites.py" \
  --vcf "$ref" --out "$work/P1L0055.reference.sites.tsv"
python "$V16_CODE_ROOT/scripts/prepare_duroc_target.py" \
  --candidate-h5 "$prep/candidate_genotypes.h5" \
  --candidate-index "$prep/candidate_variant_index.tsv" \
  --reference-sites "$work/P1L0055.reference.sites.tsv" --locus P1L0055 \
  --out-vcf "$work/P1L0055.Duroc.target.vcf" \
  --out-qc "$qc/duroc_h5_allele_orientation.tsv" \
  --out-map "$qc/duroc_gvm_marker_alignment.tsv"
bgzip -f "$work/P1L0055.Duroc.target.vcf"
tabix -f -p vcf "$work/P1L0055.Duroc.target.vcf.gz"

bcftools query -l "$ref" | sort -u > "$work/reference.samples"
bcftools query -l "$work/P1L0055.Duroc.target.vcf.gz" | sort -u > "$work/duroc.samples"
comm -12 "$work/reference.samples" "$work/duroc.samples" > "$work/sample_overlap.txt"
overlap_n="$(awk 'NF {n++} END {print n+0}' "$work/sample_overlap.txt")"
if [[ "$overlap_n" -gt 0 ]]; then
  bcftools view -S ^"$work/sample_overlap.txt" -Oz -o "$work/P1L0055.reference.no_Duroc.vcf.gz" "$ref"
  tabix -f -p vcf "$work/P1L0055.reference.no_Duroc.vcf.gz"
  analysis_ref="$work/P1L0055.reference.no_Duroc.vcf.gz"
else
  analysis_ref="$ref"
fi
printf 'metric\tvalue\nDuroc_reference_sample_overlap\t%s\nanalysis_reference\t%s\n' "$overlap_n" "$analysis_ref" > "$qc/duroc_reference_overlap.tsv"

java -jar "$BEAGLE_JAR" \
  gt="$work/P1L0055.Duroc.target.vcf.gz" ref="$analysis_ref" \
  out="$work/P1L0055.Duroc.imputed" nthreads="$THREADS"
tabix -f -p vcf "$work/P1L0055.Duroc.imputed.vcf.gz"

python "$V16_CODE_ROOT/scripts/extract_imputed_sv.py" \
  --vcf "$work/P1L0055.Duroc.imputed.vcf.gz" \
  --sv-id pp_chr2_141940037_DEL \
  --out-dosage "$work/APBB3_SV.Duroc.dosage.tsv" \
  --out-qc "$qc/duroc_APBB3_SV_imputation.tsv"
echo "V16_DUROC_IMPUTATION_COMPLETE=$work/P1L0055.Duroc.imputed.vcf.gz"
