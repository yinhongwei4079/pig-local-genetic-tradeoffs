#!/usr/bin/env bash
set -euo pipefail
source "$CODE_ROOT/config/config.sh"; activate_v20_env; mkdir_v20
manifest="$CODE_ROOT/config/frozen_bft_loci.tsv"; out="$ANALYSIS_ROOT/work/ld"; mkdir -p "$out"
tail -n +2 "$manifest" | while IFS=$'\t' read -r locus chr start end primary_bp expected land_bp land_id alpha sig; do
  mapfile -t hits < <(awk -v c="$chr" -v b="$primary_bp" '$1==c && $4==b {print $2}' "$LAND_PREFIX.bim")
  status="$out/$locus.status.tsv"
  if [[ ${#hits[@]} -ne 1 ]]; then
    printf 'locus\tstatus\tdetail\n%s\tBLOCKED_PRIMARY_NOT_UNIQUE\tmatched=%s\n' "$locus" "${#hits[@]}" > "$status"; continue
  fi
  primary_id=${hits[0]}; ids="$out/$locus.ids"; printf '%s\n%s\n' "$primary_id" "$land_id" > "$ids"
  present=$(awk 'NR==FNR{a[$1]=1;next} ($2 in a){n++} END{print n+0}' "$ids" "$LAND_PREFIX.bim")
  if [[ "$present" -ne 2 ]]; then
    printf 'locus\tstatus\tdetail\n%s\tBLOCKED_PAIR_NOT_PRESENT\tpresent=%s/2\n' "$locus" "$present" > "$status"; continue
  fi
  plink2 --bfile "$LAND_PREFIX" --extract "$ids" --memory 4096 --threads 4 \
    --ld "$primary_id" "$land_id" --out "$out/$locus.primary_vs_landrace"
  printf 'locus\tstatus\tdetail\n%s\tPASS\t%s;%s\n' "$locus" "$primary_id" "$land_id" > "$status"
done
echo "PAIR_LD_COMPLETE=$out"
