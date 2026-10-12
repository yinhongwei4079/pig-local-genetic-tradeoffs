#!/usr/bin/env bash
set -euo pipefail
source "${CODE_ROOT:?}/config/config.sh"; activate_v20_env; mkdir_v20
manifest="$ANALYSIS_ROOT/work/finemap/component_manifest.tsv"; require_file "$manifest"
status="$ANALYSIS_ROOT/results/qc/finemap_run_status.tsv"
printf 'component_id\tlocus\tchr\tstart\tend\tn_variants\tstatus\tdetail\n' > "$status"
while IFS=$'\t' read -r component locus chr start end centers roles rule; do
  [[ -n "${component:-}" ]] || continue
  dir="$ANALYSIS_ROOT/work/finemap/$component"; mkdir -p "$dir"; raw="$dir/raw"; ref="$dir/ref"
  rm -f "$dir/result.susie.tsv" "$dir/result.cs.tsv"
  if ! plink2 --bfile "$LAND_PREFIX" --chr "$chr" --from-bp "$start" --to-bp "$end" \
      --make-bed --memory 8192 --threads 8 --out "$raw"; then
    printf '%s\t%s\t%s\t%s\t%s\t0\tFAIL_REGION_EXTRACTION\tplink2\n' "$component" "$locus" "$chr" "$start" "$end" >> "$status"; continue
  fi
  n=$(wc -l < "$raw.bim")
  if (( n < 100 )); then printf '%s\t%s\t%s\t%s\t%s\t%s\tSTOP_TOO_FEW_VARIANTS\tminimum=100\n' "$component" "$locus" "$chr" "$start" "$end" "$n" >> "$status"; continue; fi
  if (( n > 12000 )); then printf '%s\t%s\t%s\t%s\t%s\t%s\tSTOP_DENSE_LD_TOO_LARGE\tmaximum=12000\n' "$component" "$locus" "$chr" "$start" "$end" "$n" >> "$status"; continue; fi
  if ! python "$CODE_ROOT/scripts/prepare_finemap_component.py" --sumstats "$LAND_SUMSTATS" --locus "$locus" \
      --start "$start" --end "$end" --bim "$raw.bim" --out "$dir/sumstats.tsv" --ids "$dir/ids.txt"; then
    printf '%s\t%s\t%s\t%s\t%s\t%s\tFAIL_SUMSTATS_ALIGNMENT\tsee stderr\n' "$component" "$locus" "$chr" "$start" "$end" "$n" >> "$status"; continue
  fi
  cp -f "$raw.bed" "$ref.bed"; cp -f "$raw.bim" "$ref.bim"; cp -f "$raw.fam" "$ref.fam"
  # PLINK2 a7.8 accepts 'zs' for Zstandard text, not 'gz'.  A square bin4
  # matrix is substantially smaller and is read exactly as float32 by R.
  set +e
  plink2 --bfile "$ref" --r-unphased square bin4 --memory 8192 --threads 8 --out "$dir/ld"
  rc=$?
  set -e
  ldfile=$(find "$dir" -maxdepth 1 -type f -name 'ld*.vcor1.bin' -print -quit)
  ldvars=$(find "$dir" -maxdepth 1 -type f -name 'ld*.vcor1*.vars' -print -quit)
  if [[ $rc -ne 0 || -z "$ldfile" || -z "$ldvars" ]]; then printf '%s\t%s\t%s\t%s\t%s\t%s\tFAIL_LD_MATRIX\tplink2_exit=%s; matrix=%s; vars=%s\n' "$component" "$locus" "$chr" "$start" "$end" "$n" "$rc" "${ldfile:-MISSING}" "${ldvars:-MISSING}" >> "$status"; continue; fi
  if Rscript "$CODE_ROOT/scripts/susie_component.R" "$dir/sumstats.tsv" "$ldfile" "$ldvars" "$dir/result" "$component" "$locus"; then
    printf '%s\t%s\t%s\t%s\t%s\t%s\tPASS\t%s\n' "$component" "$locus" "$chr" "$start" "$end" "$n" "$ldfile" >> "$status"
  else
    printf '%s\t%s\t%s\t%s\t%s\t%s\tFAIL_SUSIE\tsee stderr\n' "$component" "$locus" "$chr" "$start" "$end" "$n" >> "$status"
  fi
done < <(awk 'NR>1 && NF>0 && $1!=""' "$manifest")
python "$CODE_ROOT/scripts/collect_finemap.py"
echo "SUSIE_COMPONENT_RUNS_COMPLETE=$status"
