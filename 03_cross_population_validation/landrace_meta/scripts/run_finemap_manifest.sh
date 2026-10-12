#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
[[ $# -eq 2 ]] || { echo "usage: run_finemap_manifest.sh MANIFEST OUT_DIR" >&2; exit 2; }
manifest=$1; out=$2; mkdir -p "$out"; index="$out/finemap_index.tsv"
echo -e 'cohort\tlocus\ttrait\tcredible_set_file\tconditional_file\tstatus' > "$index"
tail -n +2 "$manifest" | while IFS=$'\t' read -r cohort locus trait sumstats ld snplist; do
  prefix="$out/${cohort}.${locus}.${trait}"
  if [[ ! -s "$sumstats" || ! -s "$ld" || ! -s "$snplist" ]]; then
    echo -e "$cohort\t$locus\t$trait\tNA\tNA\tWAITING_LD_OR_SUMSTATS" >> "$index"; continue
  fi
  if Rscript "$SCRIPT_DIR/finemap_conditional.R" "$sumstats" "$ld" "$snplist" "$prefix" 10; then
    echo -e "$cohort\t$locus\t$trait\t$prefix.susie.tsv\t$prefix.conditional.tsv\tPASS" >> "$index"
  else
    echo -e "$cohort\t$locus\t$trait\tNA\tNA\tFAILED_REVIEW_LOG" >> "$index"
  fi
done
echo "FINEMAP_MANIFEST_COMPLETE=$index"
