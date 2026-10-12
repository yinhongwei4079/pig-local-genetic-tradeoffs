#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
mkdir -p "$OUT_ROOT/work/sv_cv" "$OUT_ROOT/results/sv"
find "$OUT_ROOT/results/sv" -maxdepth 1 -type f -name '*.evaluation.tsv' -delete

tail -n +2 "$CODE_ROOT/config/candidate_loci.tsv" |
while IFS=$'\t' read -r locus chr start stop rest; do
  ids="$OUT_ROOT/work/gvm/candidate_sv_ids/${locus}.candidate_sv.ids"
  [[ -s "$ids" ]] || { echo "No matched prior SV for $locus; skipping CV"; continue; }
  unphased="$OUT_ROOT/work/gvm/${locus}.reference.unphased.vcf.gz"
  allsnps="$OUT_ROOT/work/gvm/${locus}.snp_for_imputation.vcf.gz"
  alltruth="$OUT_ROOT/work/gvm/${locus}.candidate_sv.recoded.vcf.gz"
  require_file "$unphased"; require_file "$allsnps"; require_file "$alltruth"
  for fold in 1 2 3 4 5; do
    val="$OUT_ROOT/work/gvm/sample_lists/largewhite.fold${fold}.keep"
    prefix="$OUT_ROOT/work/sv_cv/${locus}.fold${fold}"
    ref_raw="$prefix.ref.unphased.vcf.gz"; ref_phase="$prefix.ref.phased"
    target="$prefix.target.snp.vcf.gz"; truth="$prefix.truth.observed_sv.vcf.gz"
    bcftools view -S ^"$val" -Oz -o "$ref_raw" "$unphased"; bcftools index -f -t "$ref_raw"
    java -jar "$BEAGLE_JAR" gt="$ref_raw" out="$ref_phase" nthreads="$THREADS"
    bcftools index -f -t "$ref_phase.vcf.gz"
    bcftools view -S "$val" -Oz -o "$target" "$allsnps"; bcftools index -f -t "$target"
    bcftools view -S "$val" -Oz -o "$truth" "$alltruth"; bcftools index -f -t "$truth"
    java -jar "$BEAGLE_JAR" gt="$target" ref="$ref_phase.vcf.gz" out="$prefix.imputed" nthreads="$THREADS"
    python "$CODE_ROOT/scripts/evaluate_sv_imputation.py" \
      --truth "$truth" --imputed "$prefix.imputed.vcf.gz" --locus "$locus" --fold "$fold" \
      --out "$OUT_ROOT/results/sv/${locus}.fold${fold}.evaluation.tsv"
    echo "SV_CV_FOLD_COMPLETE locus=$locus fold=$fold"
  done
done
python "$CODE_ROOT/scripts/summarize_sv_cv.py" --input-dir "$OUT_ROOT/results/sv" \
  --out "$OUT_ROOT/results/tables/ST_V15_03_SV_imputation_CV.tsv" \
  --gate "$OUT_ROOT/results/qc/sv_imputation_gate.tsv"
echo "SV_IMPUTATION_CV_COMPLETE=$OUT_ROOT/results/tables/ST_V15_03_SV_imputation_CV.tsv"
