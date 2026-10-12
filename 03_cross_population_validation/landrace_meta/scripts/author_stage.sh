#!/usr/bin/env bash
set -euo pipefail
CODE_ROOT=${CODE_ROOT:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)}
source "$CODE_ROOT/config/config.sh"; activate_project_env; mkdir_v19
manifest=${1:?cohort manifest required}; fm_manifest=${2:-}; skeletal_manifest=${3:-}; mediation_file=${4:-}; functional_manifest=${5:-}
harm="$ANALYSIS_ROOT/work/harmonized_author"; meta="$ANALYSIS_ROOT/work/meta"; mkdir -p "$harm" "$meta"
python "$CODE_ROOT/scripts/harmonize_author_sumstats.py" --manifest "$manifest" --locked-loci "$CODE_ROOT/config/locked_loci.tsv" --out-dir "$harm"
python "$CODE_ROOT/scripts/meta_heterogeneity.py" --input-dir "$harm" --out-dir "$meta"
cp -f "$meta/cross_breed_meta.tsv" "$ANALYSIS_ROOT/results/tables/ST_V19_05_cross_breed_meta.tsv"
cp -f "$meta/leave_one_breed_out.tsv" "$ANALYSIS_ROOT/results/tables/ST_V19_06_leave_one_breed_out.tsv"
if [[ -n "$fm_manifest" && -s "$fm_manifest" ]]; then
  bash "$CODE_ROOT/scripts/run_finemap_manifest.sh" "$fm_manifest" "$ANALYSIS_ROOT/work/finemap"
  python "$CODE_ROOT/scripts/credible_set_overlap.py" --finemap-index "$ANALYSIS_ROOT/work/finemap/finemap_index.tsv" --out "$ANALYSIS_ROOT/results/tables/ST_V19_07_credible_set_overlap.tsv"
fi
if [[ -n "$skeletal_manifest" && -s "$skeletal_manifest" ]]; then
  Rscript "$CODE_ROOT/scripts/p1l0136_summary_coloc.R" "$skeletal_manifest" "$ANALYSIS_ROOT/results/tables/ST_V19_08_P1L0136_skeletal_coloc.tsv"
fi
if [[ -n "$mediation_file" && -s "$mediation_file" ]]; then
  Rscript "$CODE_ROOT/scripts/p1l0136_mediation.R" "$mediation_file" "sex,batch,breed" "$ANALYSIS_ROOT/results/tables/ST_V19_09_P1L0136_mediation.tsv"
fi
if [[ -n "$functional_manifest" && -s "$functional_manifest" && -s "$ANALYSIS_ROOT/work/finemap/all_credible_variants.tsv" ]]; then
  python "$CODE_ROOT/scripts/functional_gate.py" --meta "$ANALYSIS_ROOT/results/tables/ST_V19_05_cross_breed_meta.tsv" \
    --credible-variants "$ANALYSIS_ROOT/work/finemap/all_credible_variants.tsv" --annotation-manifest "$functional_manifest" --out-dir "$ANALYSIS_ROOT/results/qc"
else
  echo -e "gate\tstatus\tdetail\nindependent_genetic_evidence\tGATED\tFunctional annotation not run until both genetic gate and inputs are ready" > "$ANALYSIS_ROOT/results/qc/functional_gate.tsv"
fi
python "$CODE_ROOT/scripts/build_v19_report.py" --analysis-root "$ANALYSIS_ROOT" --code-root "$CODE_ROOT"
echo "V19_AUTHOR_STAGE_COMPLETE=$ANALYSIS_ROOT"
