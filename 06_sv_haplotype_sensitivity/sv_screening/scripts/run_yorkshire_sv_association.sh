#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
assoc="$OUT_ROOT/results/sv/yorkshire_association"
mkdir -p "$assoc"
python "$CODE_ROOT/scripts/build_yorkshire_association_plan.py" \
  --screen "$OUT_ROOT/results/tables/ST_V15_01_Yorkshire_screen.tsv" \
  --cv "$OUT_ROOT/results/tables/ST_V15_03_SV_imputation_CV.tsv" \
  --match "$OUT_ROOT/results/qc/candidate_sv_reference_match.tsv" \
  --pgen-dir "$OUT_ROOT/work/sv_imputation" --out "$OUT_ROOT/work/yorkshire/association_plan.tsv"

tail -n +2 "$OUT_ROOT/work/yorkshire/association_plan.tsv" |
while IFS=$'\t' read -r locus chr trait scale pheno lead sv gene tissue pph4; do
  pfile="$OUT_ROOT/work/sv_imputation/${locus}.imputed"
  tag="${locus}.${trait}.${scale}"
  if [[ ! -s "$assoc/${tag}.unconditional.${pheno}.glm.linear" ]]; then
    plink2 --pfile "$pfile" --pheno "$OUT_ROOT/work/yorkshire/phenotypes.tsv" --pheno-name "$pheno" \
      --covar "$OUT_ROOT/work/yorkshire/yorkshire_pca.eigenvec" --covar-name PC1-PC10 \
      --glm hide-covar --out "$assoc/${tag}.unconditional"
  fi
  if [[ ! -s "$assoc/${tag}.condition_lead.${pheno}.glm.linear" ]]; then
    plink2 --pfile "$pfile" --pheno "$OUT_ROOT/work/yorkshire/phenotypes.tsv" --pheno-name "$pheno" \
      --covar "$OUT_ROOT/work/yorkshire/yorkshire_pca.eigenvec" --covar-name PC1-PC10 \
      --condition "$lead" --glm hide-covar --out "$assoc/${tag}.condition_lead"
  fi
  safe_sv="$(printf '%s' "$sv" | tr ':*/<>|' '_')"
  plink2 --pfile "$pfile" --pheno "$OUT_ROOT/work/yorkshire/phenotypes.tsv" --pheno-name "$pheno" \
    --covar "$OUT_ROOT/work/yorkshire/yorkshire_pca.eigenvec" --covar-name PC1-PC10 \
    --condition "$sv" --glm hide-covar --out "$assoc/${tag}.condition_sv.${safe_sv}"
done
python "$CODE_ROOT/scripts/integrate_sv_mechanism.py" \
  --plan "$OUT_ROOT/work/yorkshire/association_plan.tsv" --assoc-dir "$assoc" \
  --cv "$OUT_ROOT/results/tables/ST_V15_03_SV_imputation_CV.tsv" \
  --out "$OUT_ROOT/results/tables/ST_V15_04_SV_mechanism_validation.tsv"
echo "YORKSHIRE_SV_ASSOCIATION_COMPLETE=$OUT_ROOT/results/tables/ST_V15_04_SV_mechanism_validation.tsv"
