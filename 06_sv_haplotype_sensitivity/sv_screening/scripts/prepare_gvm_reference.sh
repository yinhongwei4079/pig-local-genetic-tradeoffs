#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
for tool in python bcftools tabix java; do command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 2; }; done
require_file "$BEAGLE_JAR"
require_file "$GVM_ROOT/SV_1_18Xok.vcf.gz"
require_file "$GVM_EQTL_ROOT/MOESM3.xlsx"
mkdir -p "$OUT_ROOT/work/gvm" "$OUT_ROOT/results/qc"

python "$CODE_ROOT/scripts/extract_sv_eqtl_evidence.py" \
  --input-dir "$GVM_EQTL_ROOT" --loci "$CODE_ROOT/config/candidate_loci.tsv" \
  --out "$OUT_ROOT/results/tables/ST_V15_02_SV_eQTL_all_locus_hits.tsv"

bcftools query -l "$GVM_ROOT/SV_1_18Xok.vcf.gz" > "$OUT_ROOT/work/gvm/gvm_vcf_samples.txt"
# This step builds the GVM reference panel and the internal Large White CV folds.
# Do not inherit/exclude any Yorkshire target list here. Target/reference overlap is
# audited later, immediately before Yorkshire imputation, where it belongs.
python "$CODE_ROOT/scripts/build_gvm_sample_lists.py" \
  --metadata "$GVM_EQTL_ROOT/MOESM3.xlsx" \
  --vcf-samples "$OUT_ROOT/work/gvm/gvm_vcf_samples.txt" \
  --out-dir "$OUT_ROOT/work/gvm/sample_lists"

id_dir="$OUT_ROOT/work/gvm/candidate_sv_ids"
mkdir -p "$id_dir"
find "$id_dir" -maxdepth 1 -type f -name '*.candidate_sv.ids' -delete
marker_qc="$OUT_ROOT/results/qc/gvm_locus_marker_counts.tsv"
printf 'locus\tchromosome\tsnp_markers\tcandidate_sv_markers\ttotal_reference_markers\n' > "$marker_qc"

rename="$OUT_ROOT/work/gvm/rename_chromosomes.tsv"
: > "$rename"
for c in $(seq 1 18) X; do printf 'chr%s\t%s\n%s\t%s\n' "$c" "$c" "$c" "$c" >> "$rename"; done

for vcf in "$GVM_ROOT/SV_1_18Xok.vcf.gz" "$GVM_ROOT"/SNP_InDel_{1,2,7,13}ok.vcf.gz; do
  require_file "$vcf"
  [[ -s "$vcf.csi" || -s "$vcf.tbi" ]] || bcftools index --threads "$THREADS" -f "$vcf"
done

require_indexed_contig() {
  local vcf="$1" token="$2"
  bcftools index -s "$vcf" | awk -v token="$token" '$1==token {found=1} END {exit(found?0:1)}' || {
    echo "Indexed contig not present: file=$vcf contig=$token" >&2
    exit 2
  }
}

tail -n +2 "$CODE_ROOT/config/candidate_loci.tsv" |
while IFS=$'\t' read -r locus chr start stop t1 t2 yt1 yt2 rawdir breeddir role; do
  expected_candidates="$(awk -F '\t' -v locus="$locus" 'NR>1 && $1==locus {n++} END {print n+0}' "$CODE_ROOT/config/candidate_sv_prior.tsv")"
  if [[ "$expected_candidates" -eq 0 ]]; then
    echo "GVM_REFERENCE_SKIP_NO_SV_PRIOR locus=$locus"
    continue
  fi
  snp_vcf="$GVM_ROOT/SNP_InDel_${chr}ok.vcf.gz"
  sv_vcf="$GVM_ROOT/SV_1_18Xok.vcf.gz"
  left=$(( start > 1000000 ? start - 1000000 : 1 )); right=$(( stop + 1000000 ))
  # The released GVM SNP/InDel files store records on numeric contigs (1,2,...),
  # while the released SV file stores records on chr-prefixed contigs (chr1,...).
  # Both headers declare extra aliases, so header-only detection is incorrect.
  snp_token="$chr"
  sv_token="chr$chr"
  require_indexed_contig "$snp_vcf" "$snp_token"
  require_indexed_contig "$sv_vcf" "$sv_token"
  snp_region="${snp_token}:${left}-${right}"
  sv_region="${sv_token}:${left}-${right}"
  echo "GVM_REGION_RESOLUTION locus=$locus snp_contig=$snp_token sv_contig=$sv_token interval=${left}-${right}"
  snp_out="$OUT_ROOT/work/gvm/${locus}.snp.vcf.gz"
  sv_out="$OUT_ROOT/work/gvm/${locus}.sv.vcf.gz"
  combined="$OUT_ROOT/work/gvm/${locus}.reference.unphased.vcf.gz"
  phased="$OUT_ROOT/work/gvm/${locus}.reference.phased"

  bcftools view --threads "$THREADS" -S "$OUT_ROOT/work/gvm/sample_lists/pigs.keep" -r "$snp_region" -m2 -M2 "$snp_vcf" -Ou | \
    bcftools annotate --rename-chrs "$rename" --set-id +'%CHROM\_%POS\_%REF\_%FIRST_ALT' -Ou | \
    bcftools +fill-tags -Ou -- -t MAF,AC,AN | \
    bcftools view -i 'F_MISSING<0.5 && MAF[0]>=0.005' -Ou | \
    bcftools norm -d all -Oz -o "$snp_out"
  bcftools index -f -t "$snp_out"

  bcftools view --threads "$THREADS" -S "$OUT_ROOT/work/gvm/sample_lists/pigs.keep" -r "$sv_region" -m2 -M2 "$sv_vcf" -Ou | \
    bcftools annotate --rename-chrs "$rename" --set-id +'%CHROM\_%POS\_%REF\_%FIRST_ALT' -Ou | \
    bcftools +fill-tags -Ou -- -t MAF,AC,AN | \
    bcftools view -Oz -o "$sv_out"
  bcftools index -f -t "$sv_out"

  python "$CODE_ROOT/scripts/match_sv_priors.py" \
    --prior "$CODE_ROOT/config/candidate_sv_prior.tsv" --vcf-dir "$OUT_ROOT/work/gvm" \
    --out "$OUT_ROOT/results/qc/candidate_sv_reference_match.tsv" --id-dir "$OUT_ROOT/work/gvm/candidate_sv_ids"
  ids="$OUT_ROOT/work/gvm/candidate_sv_ids/${locus}.candidate_sv.ids"
  require_file "$ids"
  observed_candidates="$(awk 'NF {n++} END {print n+0}' "$ids")"
  [[ "$observed_candidates" -eq "$expected_candidates" ]] || {
    echo "Candidate SV count mismatch for $locus: expected=$expected_candidates observed=$observed_candidates" >&2
    exit 2
  }
  candidate_sv="$OUT_ROOT/work/gvm/${locus}.candidate_sv.recoded.vcf.gz"
  python "$CODE_ROOT/scripts/recode_sv_for_imputation.py" --input "$sv_out" --ids "$ids" | bcftools view -Oz -o "$candidate_sv"
  bcftools index -f -t "$candidate_sv"
  candidate_positions="$OUT_ROOT/work/gvm/${locus}.candidate_sv.positions.tsv"
  bcftools query -f '%CHROM\t%POS\n' "$candidate_sv" | sort -u > "$candidate_positions"
  snp_for_imputation="$OUT_ROOT/work/gvm/${locus}.snp_for_imputation.vcf.gz"
  bcftools view -T ^"$candidate_positions" -Oz -o "$snp_for_imputation" "$snp_out"
  bcftools index -f -t "$snp_for_imputation"
  snp_markers="$(bcftools index -n "$snp_for_imputation")"
  candidate_markers="$(bcftools index -n "$candidate_sv")"
  [[ "$snp_markers" -ge 1000 ]] || {
    echo "Insufficient SNP anchors for $locus: observed=$snp_markers required>=1000" >&2
    exit 2
  }
  [[ "$candidate_markers" -eq "$expected_candidates" ]] || {
    echo "Candidate SV VCF count mismatch for $locus: expected=$expected_candidates observed=$candidate_markers" >&2
    exit 2
  }
  cmp <(bcftools query -l "$snp_for_imputation") <(bcftools query -l "$candidate_sv") || { echo "Sample order mismatch in $locus" >&2; exit 2; }
  bcftools concat -a -D -Ou "$snp_for_imputation" "$candidate_sv" | bcftools sort -Oz -o "$combined"
  bcftools index -f -t "$combined"
  total_markers="$(bcftools index -n "$combined")"
  expected_total=$((snp_markers + candidate_markers))
  [[ "$total_markers" -eq "$expected_total" ]] || {
    echo "Combined marker count mismatch for $locus: expected=$expected_total observed=$total_markers" >&2
    exit 2
  }
  printf '%s\t%s\t%s\t%s\t%s\n' "$locus" "$chr" "$snp_markers" "$candidate_markers" "$total_markers" >> "$marker_qc"
  echo "GVM_MARKER_GATE=PASS locus=$locus snps=$snp_markers candidate_svs=$candidate_markers total=$total_markers"
  java -jar "$BEAGLE_JAR" gt="$combined" out="$phased" nthreads="$THREADS"
  bcftools index -f -t "$phased.vcf.gz"
  echo "GVM_LOCUS_REFERENCE_COMPLETE locus=$locus candidates=$observed_candidates"
done

python "$CODE_ROOT/scripts/match_sv_priors.py" \
  --prior "$CODE_ROOT/config/candidate_sv_prior.tsv" --vcf-dir "$OUT_ROOT/work/gvm" \
  --out "$OUT_ROOT/results/qc/candidate_sv_reference_match.tsv" --id-dir "$OUT_ROOT/work/gvm/candidate_sv_ids"
python - "$CODE_ROOT/config/candidate_sv_prior.tsv" "$OUT_ROOT/results/qc/candidate_sv_reference_match.tsv" <<'PY'
import sys
import pandas as pd
prior = pd.read_csv(sys.argv[1], sep="\t")
match = pd.read_csv(sys.argv[2], sep="\t")
matched = match["matched"].astype(str).str.lower().eq("true")
if len(match) != len(prior) or not matched.all():
    raise SystemExit(f"candidate SV reference audit failed: matched={int(matched.sum())}/{len(prior)}")
print(f"GVM_CANDIDATE_REFERENCE_AUDIT=PASS matched={len(match)}/{len(prior)}")
PY
echo "GVM_REFERENCE_PREPARATION_COMPLETE=$OUT_ROOT/work/gvm"
