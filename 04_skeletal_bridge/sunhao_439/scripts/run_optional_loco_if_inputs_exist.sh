#!/usr/bin/env bash
set -euo pipefail

# Optional only. The main V22 pipeline never calls this file.
CODE_ROOT="${CODE_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$CODE_ROOT/config/config.sh"
activate_project_env

OPT="$CODE_ROOT/inputs/optional_loco"
"$CODE_ROOT/scripts/preflight_optional_loco.sh" "$OPT" | tee "$WORK_DIR/optional_loco_preflight.tsv"
grep -q 'LOCO_STATUS=INPUTS_AVAILABLE' "$WORK_DIR/optional_loco_preflight.tsv" || {
  echo "Optional LOCO skipped: the received package does not contain the required individual-level files."
  exit 0
}

PLINK2="${PLINK2:-$(command -v plink2 || true)}"
GCTA="${GCTA:-$(command -v gcta64 || command -v gcta || true)}"
[[ -n "$PLINK2" && -n "$GCTA" ]] || { echo "plink2 and gcta are required" >&2; exit 1; }
OUT="$ANALYSIS_ROOT/optional_loco"
mkdir -p "$OUT"

"$PLINK2" --bfile "$OPT/439_genomewide" --chr 1-6,8-18 --maf 0.01 --geno 0.10 --mind 0.10 --make-bed --out "$OUT/439_nonchr7"
"$GCTA" --bfile "$OUT/439_nonchr7" --make-grm --out "$OUT/439_LOCO_chr7" --thread-num "${SLURM_CPUS_PER_TASK:-20}"

# The target-region BFILE must preserve the received VCF ALT allele as A1.
"$PLINK2" --vcf "$INPUT_DIR/chr7_for_shenzhen.vcf" --double-id --make-bed --out "$OUT/439_chr7_target"
for spec in rib:1 thoracolumbar:11; do
  trait="${spec%%:*}"
  mpheno="${spec##*:}"
  "$GCTA" --mlma --bfile "$OUT/439_chr7_target" --grm "$OUT/439_LOCO_chr7" \
    --pheno "$OPT/439_pheno.txt" --mpheno "$mpheno" --qcovar "$OPT/439_pc123.qcovar" \
    --out "$OUT/${trait}.LOCO_chr7" --thread-num "${SLURM_CPUS_PER_TASK:-20}"
done
echo "OPTIONAL_LOCO_COMPLETE=$OUT"

