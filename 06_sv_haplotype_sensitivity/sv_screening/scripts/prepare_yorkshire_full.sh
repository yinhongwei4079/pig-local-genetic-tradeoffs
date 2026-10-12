#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for tool in python plink2 bcftools java; do command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 2; }; done
require_file "$YORKSHIRE_FULL/geno.tar.gz"
mkdir -p "$YORKSHIRE_FULL/extracted" "$YORKSHIRE_SCREEN/phenotypes" "$OUT_ROOT/work/yorkshire"
tar -xzf "$YORKSHIRE_FULL/geno.tar.gz" -C "$YORKSHIRE_FULL/extracted"
tar -xzf "$YORKSHIRE_SCREEN/phe.tar.gz" -C "$YORKSHIRE_SCREEN/phenotypes"
python "$CODE_ROOT/scripts/locate_yorkshire_genotype.py" --root "$YORKSHIRE_FULL/extracted" --out "$OUT_ROOT/work/yorkshire/genotype.env"
python "$CODE_ROOT/scripts/build_yorkshire_phenotypes.py" --root "$YORKSHIRE_SCREEN/phenotypes" --out "$OUT_ROOT/work/yorkshire/phenotypes.tsv"
source "$OUT_ROOT/work/yorkshire/genotype.env"

case "$YORKSHIRE_GENOTYPE_KIND" in
  pfile) base=(--pfile "$YORKSHIRE_GENOTYPE_PATH") ;;
  bfile) base=(--bfile "$YORKSHIRE_GENOTYPE_PATH") ;;
  vcf)   plink2 --vcf "$YORKSHIRE_GENOTYPE_PATH" dosage=DS --double-id --make-pgen --out "$OUT_ROOT/work/yorkshire/yorkshire_full"
         base=(--pfile "$OUT_ROOT/work/yorkshire/yorkshire_full") ;;
  *) echo "Unknown genotype kind" >&2; exit 2 ;;
esac
plink2 "${base[@]}" --maf 0.05 --geno 0.02 --indep-pairwise 200 50 0.2 --out "$OUT_ROOT/work/yorkshire/pca_prune"
plink2 "${base[@]}" --extract "$OUT_ROOT/work/yorkshire/pca_prune.prune.in" --pca approx 20 --out "$OUT_ROOT/work/yorkshire/yorkshire_pca"
awk 'NR>1 {print $2}' "$OUT_ROOT/work/yorkshire/yorkshire_pca.eigenvec" > "$OUT_ROOT/work/yorkshire/yorkshire_samples.txt"
echo "YORKSHIRE_FULL_PREPARATION_COMPLETE=$OUT_ROOT/work/yorkshire"
