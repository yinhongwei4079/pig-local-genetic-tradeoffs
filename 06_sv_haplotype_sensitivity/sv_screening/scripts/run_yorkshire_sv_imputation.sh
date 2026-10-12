#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
source "$OUT_ROOT/work/yorkshire/genotype.env"
require_file "$OUT_ROOT/results/qc/sv_imputation_gate.tsv"

case "$YORKSHIRE_GENOTYPE_KIND" in pfile) base=(--pfile "$YORKSHIRE_GENOTYPE_PATH");; bfile) base=(--bfile "$YORKSHIRE_GENOTYPE_PATH");; vcf) base=(--pfile "$OUT_ROOT/work/yorkshire/yorkshire_full");; esac

# Exact/normalized ID overlap is audited and any overlap is removed from the GVM reference.
python "$CODE_ROOT/scripts/build_gvm_sample_lists.py" --metadata "$GVM_EQTL_ROOT/MOESM3.xlsx" \
  --vcf-samples "$OUT_ROOT/work/gvm/gvm_vcf_samples.txt" --target-samples "$OUT_ROOT/work/yorkshire/yorkshire_samples.txt" \
  --out-dir "$OUT_ROOT/work/gvm/sample_lists_with_yorkshire"
overlap="$OUT_ROOT/work/gvm/sample_lists_with_yorkshire/target_overlap.remove"

tail -n +2 "$CODE_ROOT/config/candidate_loci.tsv" |
while IFS=$'\t' read -r locus chr start stop rest; do
  grep -q "^${locus}"$'\tTrue' "$OUT_ROOT/results/qc/sv_imputation_gate.tsv" || { echo "No cross-validated SV in $locus; skip"; continue; }
  prefix="$OUT_ROOT/work/sv_imputation/${locus}"
  plink2 "${base[@]}" --chr "$chr" --from-bp $((start>1000000?start-1000000:1)) --to-bp $((stop+1000000)) \
    --set-all-var-ids '@_#_$r_$a' --new-id-max-allele-len 200 missing --export vcf bgz id-paste=iid --out "$prefix.target"
  bcftools index -f -t "$prefix.target.vcf.gz"
  ref="$OUT_ROOT/work/gvm/${locus}.reference.phased.vcf.gz"
  if [[ -s "$overlap" ]]; then
    bcftools view -S ^"$overlap" -Oz -o "$prefix.reference.no_overlap.vcf.gz" "$ref"
    bcftools index -f -t "$prefix.reference.no_overlap.vcf.gz"; ref="$prefix.reference.no_overlap.vcf.gz"
  fi
  java -jar "$BEAGLE_JAR" gt="$prefix.target.vcf.gz" ref="$ref" out="$prefix.imputed" nthreads="$THREADS"
  bcftools index -f -t "$prefix.imputed.vcf.gz"
  plink2 --vcf "$prefix.imputed.vcf.gz" dosage=DS --double-id --make-pgen --out "$prefix.imputed"
done
echo "YORKSHIRE_SV_IMPUTATION_COMPLETE=$OUT_ROOT/work/sv_imputation"
