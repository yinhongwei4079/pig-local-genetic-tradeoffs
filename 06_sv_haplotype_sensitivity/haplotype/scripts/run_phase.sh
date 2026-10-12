#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for x in python java bcftools bgzip tabix gzip; do command -v "$x" >/dev/null || { echo "Missing tool: $x" >&2; exit 2; }; done
require_file "$BEAGLE_JAR"
prep="$V13_OUT_ROOT/work/duroc_prepare"; work="$V18_OUT_ROOT/work/phase"; qc="$V18_OUT_ROOT/results/qc"; mkdir -p "$work" "$qc"
require_file "$prep/candidate_genotypes.h5"; require_file "$prep/candidate_variant_index.tsv"
tail -n +2 "$V18_CODE_ROOT/config/candidate_loci.tsv" | while IFS=$'\t' read -r locus chr trait1 trait2 direction role; do
  [[ -n "${locus//[[:space:]]/}" ]] || continue
  [[ -z "${V18_ONLY_LOCUS:-}" || "$locus" == "$V18_ONLY_LOCUS" ]] || continue
  original="$V15_OUT_ROOT/work/gvm/${locus}.reference.phased.vcf.gz"; unphased="$V15_OUT_ROOT/work/gvm/${locus}.reference.unphased.vcf.gz"; require_file "$original"; require_file "$unphased"
  if gzip -t "$original" 2>/dev/null; then ref="$original"; state=ORIGINAL_BGZF_PASS; else
    java -jar "$BEAGLE_JAR" gt="$unphased" out="$work/${locus}.reference.repaired" nthreads="$THREADS"
    tabix -f -p vcf "$work/${locus}.reference.repaired.vcf.gz"; ref="$work/${locus}.reference.repaired.vcf.gz"; state=REPAIRED_FROM_UNPHASED
  fi
  ln -sfn "$ref" "$work/${locus}.GVM.phased.vcf.gz"
  python "$V18_CODE_ROOT/scripts/build_reference_sites.py" --vcf "$ref" --out "$work/${locus}.reference.sites.tsv"
  required_positions="$(awk -F $'\t' -v l="$locus" 'NR>1 && $1==l {a[++n]=$5} END {for(i=1;i<=n;i++) printf "%s%s", (i>1?",":""), a[i]}' "$V18_CODE_ROOT/config/anchor_variants.tsv")"
  [[ -n "$required_positions" ]] || { echo "No required anchor positions for $locus" >&2; exit 2; }
  python "$V18_CODE_ROOT/scripts/prepare_duroc_target.py" --candidate-h5 "$prep/candidate_genotypes.h5" --candidate-index "$prep/candidate_variant_index.tsv" --reference-sites "$work/${locus}.reference.sites.tsv" --locus "$locus" --chr "$chr" --required-positions "$required_positions" --out-vcf "$work/${locus}.Duroc.target.vcf" --out-qc "$qc/${locus}.allele_orientation.tsv" --out-map "$qc/${locus}.marker_alignment.tsv"
  bgzip -f "$work/${locus}.Duroc.target.vcf"; tabix -f -p vcf "$work/${locus}.Duroc.target.vcf.gz"
  bcftools query -l "$ref" | sort -u > "$work/${locus}.reference.samples"; bcftools query -l "$work/${locus}.Duroc.target.vcf.gz" | sort -u > "$work/${locus}.duroc.samples"; comm -12 "$work/${locus}.reference.samples" "$work/${locus}.duroc.samples" > "$work/${locus}.overlap.samples"
  if [[ -s "$work/${locus}.overlap.samples" ]]; then bcftools view -S ^"$work/${locus}.overlap.samples" -Oz -o "$work/${locus}.reference.noDuroc.vcf.gz" "$ref"; tabix -f -p vcf "$work/${locus}.reference.noDuroc.vcf.gz"; aref="$work/${locus}.reference.noDuroc.vcf.gz"; else aref="$ref"; fi
  study_only_required="$(awk -F $'\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="study_only_required_anchor_n") c=i} NR==2 && c {print $c}' "$qc/${locus}.allele_orientation.tsv")"
  [[ "$study_only_required" =~ ^[0-9]+$ ]] || { echo "$locus: invalid study_only_required_anchor_n='$study_only_required'" >&2; exit 2; }
  reference_only_required="$(awk -F $'\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="reference_only_required_anchor_n") c=i} NR==2 && c {print $c}' "$qc/${locus}.allele_orientation.tsv")"
  [[ "$reference_only_required" =~ ^[0-9]+$ ]] || { echo "$locus: invalid reference_only_required_anchor_n='$reference_only_required'" >&2; exit 2; }
  if (( study_only_required > 0 && reference_only_required > 0 )); then
    # Mixed ascertainment: first impute reference-only anchors, inject their
    # high-confidence genotypes into the original target (which retains the
    # study-only anchors), then jointly phase all Duroc markers internally.
    phase_mode=TWO_STAGE_REFERENCE_IMPUTE_THEN_DUROC_INTERNAL_PHASE
    phase_reference="$aref"
    reference_only_positions="$(awk -F $'\t' 'NR>1 && $5=="required_GVM_reference_only_anchor" {a[++n]=$1} END {for(i=1;i<=n;i++) printf "%s%s", (i>1?",":""), a[i]}' "$qc/${locus}.marker_alignment.tsv")"
    [[ -n "$reference_only_positions" ]] || { echo "$locus: reference-only anchor count is positive but no positions were recorded" >&2; exit 2; }
    java -jar "$BEAGLE_JAR" gt="$work/${locus}.Duroc.target.vcf.gz" ref="$aref" out="$work/${locus}.Duroc.reference_assisted" nthreads="$THREADS"
    tabix -f -p vcf "$work/${locus}.Duroc.reference_assisted.vcf.gz"
    python "$V18_CODE_ROOT/scripts/inject_reference_imputed_anchors.py" \
      --target "$work/${locus}.Duroc.target.vcf.gz" \
      --imputed "$work/${locus}.Duroc.reference_assisted.vcf.gz" \
      --positions "$reference_only_positions" \
      --out-vcf "$work/${locus}.Duroc.combined.target.vcf" \
      --out-audit "$qc/${locus}.reference_only_imputation_qc.tsv" \
      --min-dr2 0.80 --min-call-rate 0.95 --min-maf 0.01
    bgzip -f "$work/${locus}.Duroc.combined.target.vcf"
    tabix -f -p vcf "$work/${locus}.Duroc.combined.target.vcf.gz"
    java -jar "$BEAGLE_JAR" gt="$work/${locus}.Duroc.combined.target.vcf.gz" out="$work/${locus}.Duroc.phased" nthreads="$THREADS"
  elif (( study_only_required > 0 )); then
    # Beagle's ref= mode discards target-only sites.  Phase the Duroc target
    # internally whenever a required anchor is absent from the GVM reference.
    phase_mode=DUROC_INTERNAL_PHASE_REQUIRED_STUDY_ONLY
    phase_reference=NONE
    java -jar "$BEAGLE_JAR" gt="$work/${locus}.Duroc.target.vcf.gz" out="$work/${locus}.Duroc.phased" nthreads="$THREADS"
  else
    if (( reference_only_required > 0 )); then phase_mode=GVM_REFERENCE_ASSISTED_REQUIRED_REFERENCE_ONLY; else phase_mode=GVM_REFERENCE_ASSISTED; fi
    phase_reference="$aref"
    java -jar "$BEAGLE_JAR" gt="$work/${locus}.Duroc.target.vcf.gz" ref="$aref" out="$work/${locus}.Duroc.phased" nthreads="$THREADS"
  fi
  tabix -f -p vcf "$work/${locus}.Duroc.phased.vcf.gz"

  anchor_audit="$qc/${locus}.phase_anchor_verification.tsv"
  printf 'locus\tchr\tposition\tobserved_records\tstatus\n' > "$anchor_audit"
  anchor_failure=0
  IFS=',' read -r -a required_array <<< "$required_positions"
  for required_pos in "${required_array[@]}"; do
    observed_records="$(bcftools view -H -r "${chr}:${required_pos}-${required_pos}" "$work/${locus}.Duroc.phased.vcf.gz" | awk -F $'\t' -v p="$required_pos" '$2==p {n++} END {print n+0}')"
    if [[ "$observed_records" -eq 1 ]]; then anchor_status=PASS; else anchor_status=FAIL; anchor_failure=1; fi
    printf '%s\t%s\t%s\t%s\t%s\n' "$locus" "$chr" "$required_pos" "$observed_records" "$anchor_status" >> "$anchor_audit"
  done
  if (( anchor_failure > 0 )); then
    echo "$locus: at least one required anchor is absent or duplicated after phasing; see $anchor_audit" >&2
    exit 2
  fi
  printf 'locus\treference_status\tphase_mode\treference_used\tstudy_only_required_anchor_n\treference_only_required_anchor_n\trequired_anchor_verified_n\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$locus" "$state" "$phase_mode" "$phase_reference" "$study_only_required" "$reference_only_required" "${#required_array[@]}" > "$qc/${locus}.phase_reference.tsv"
  echo "PHASE_MODE=$phase_mode locus=$locus study_only_required=$study_only_required reference_only_required=$reference_only_required anchors_verified=${#required_array[@]}"
done
echo "V18_PHASE_COMPLETE=$work"
