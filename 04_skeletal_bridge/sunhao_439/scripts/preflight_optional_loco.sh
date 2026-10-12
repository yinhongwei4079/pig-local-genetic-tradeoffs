#!/usr/bin/env bash
set -euo pipefail

# This preflight is intentionally not part of the main pipeline.  It documents the
# exact files that would be required for a true chromosome-7-excluded rerun.
ROOT="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/inputs/optional_loco}"
required=(
  "$ROOT/439_genomewide.bed"
  "$ROOT/439_genomewide.bim"
  "$ROOT/439_genomewide.fam"
  "$ROOT/439_pheno.txt"
  "$ROOT/439_pc123.qcovar"
)
missing=0
for f in "${required[@]}"; do
  if [[ ! -s "$f" ]]; then
    echo -e "MISSING\t$f"
    missing=$((missing+1))
  else
    echo -e "FOUND\t$f"
  fi
done
if (( missing > 0 )); then
  echo "LOCO_STATUS=NOT_RUN_MISSING_INPUTS missing=$missing"
  exit 0
fi
echo "LOCO_STATUS=INPUTS_AVAILABLE"

