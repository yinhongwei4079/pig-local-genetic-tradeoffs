#!/usr/bin/env bash
set -euo pipefail
source "${CODE_ROOT:?}/config/config.sh"; activate_v20_env; mkdir_v20
command -v plink2 >/dev/null || { echo "plink2 missing" >&2; exit 1; }
command -v gcta >/dev/null || { echo "gcta missing" >&2; exit 1; }

work="$ANALYSIS_ROOT/work/cojo"
status="$ANALYSIS_ROOT/results/qc/cojo_run_status.tsv"
printf 'locus\tanalysis\tstatus\texit_code\toutput_prefix\n' > "$status"

run_gcta() {
  local locus=$1 analysis=$2 out=$3; shift 3
  set +e
  gcta --bfile "$work/${locus}.ref" \
    --cojo-file "$work/${locus}.ma" \
    --thread-num 8 "$@" --out "$out"
  local rc=$?
  set -e
  local state=PASS
  [[ $rc -eq 0 ]] || state=FAIL
  printf '%s\t%s\t%s\t%s\t%s\n' "$locus" "$analysis" "$state" "$rc" "$out" >> "$status"
  return 0
}

while IFS=$'\t' read -r locus chr start end primary_bp primary_expected land_bp land_id alpha region_sig; do
  # A blank record must never resolve to "$work/.ma".  This also protects
  # against trailing blank lines introduced during Windows/server transfer.
  [[ -n "${locus:-}" ]] || continue
  prefix="$work/${locus}.ref"
  require_file "$work/${locus}.ma"
  plink2 --bfile "$LAND_PREFIX" --chr "$chr" --from-bp "$start" --to-bp "$end" \
    --make-bed --memory 8192 --threads 8 --out "$prefix"
  awk '{print $2}' "$prefix.bim" > "$work/${locus}.extract"
  primary_id=$(awk -v bp="$primary_bp" '$4==bp{print $2; exit}' "$prefix.bim")
  observed_land_id=$(awk -v bp="$land_bp" '$4==bp{print $2; exit}' "$prefix.bim")
  if [[ -z "$primary_id" || -z "$observed_land_id" ]]; then
    printf '%s\tinput_coordinates\tFAIL\t2\t%s\n' "$locus" "$prefix" >> "$status"
    continue
  fi
  printf '%s\n' "$primary_id" > "$work/${locus}.primary.snplist"
  printf '%s\n' "$observed_land_id" > "$work/${locus}.landlead.snplist"
  printf '%s\n%s\n' "$primary_id" "$observed_land_id" | awk '!seen[$0]++' > "$work/${locus}.both.snplist"
  printf 'locus\tprimary_id\tlandrace_lead_id\n%s\t%s\t%s\n' "$locus" "$primary_id" "$observed_land_id" > "$work/${locus}.resolved_ids.tsv"

  run_gcta "$locus" stepwise "$work/${locus}.stepwise" \
    --cojo-slct --cojo-p "$alpha" --cojo-wind 10000 --cojo-collinear 0.9
  run_gcta "$locus" condition_primary "$work/${locus}.cond_primary" \
    --cojo-cond "$work/${locus}.primary.snplist" --cojo-collinear 0.9
  run_gcta "$locus" condition_landrace_lead "$work/${locus}.cond_landlead" \
    --cojo-cond "$work/${locus}.landlead.snplist" --cojo-collinear 0.9
  run_gcta "$locus" condition_both "$work/${locus}.cond_both" \
    --cojo-cond "$work/${locus}.both.snplist" --cojo-collinear 0.9
done < <(awk 'NR>1 && NF>0 && $1!=""' "$CODE_ROOT/config/frozen_bft_loci.tsv")

echo "COJO_RUNS_COMPLETE=$status"
