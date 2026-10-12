#!/usr/bin/env bash
set -euo pipefail
source "${CODE_ROOT}/config/config.sh"
activate_project_env
EX="${WORK_DIR}/extracted"; TAB="${RESULT_DIR}/tables"; TMP="${WORK_DIR}/coloc"
mkdir -p "${TAB}" "${TMP}"

Rscript "${CODE_ROOT}/scripts/run_full_coloc.R" \
  "${EX}/full_eQTL_locked_loci.tsv.gz" "${CODE_ROOT}/config/locked_loci.tsv" "${GWAS_DIR}" eQTL \
  "${TAB}/ST_V23_03_full_eQTL_coloc.tsv" "${TMP}/eQTL_leads.tsv" 100 primary_full_summary \
  "${CODE_ROOT}/config/preregistered_candidates.tsv"

Rscript "${CODE_ROOT}/scripts/run_full_coloc.R" \
  "${EX}/full_sQTL_locked_loci.tsv.gz" "${CODE_ROOT}/config/locked_loci.tsv" "${GWAS_DIR}" sQTL \
  "${TAB}/ST_V23_04_full_sQTL_coloc.tsv" "${TMP}/sQTL_leads.tsv" 100 primary_full_summary \
  "${CODE_ROOT}/config/preregistered_candidates.tsv"

python "${CODE_ROOT}/scripts/combine_tsv.py" --out "${TAB}/ST_V23_05_lead_variants.tsv" \
  "${TMP}/eQTL_leads.tsv" "${TMP}/sQTL_leads.tsv"

if [[ -s "${V22_ROOT}/results/tables/ST_V22_10_rib_received_GCTA.tsv" && -s "${V22_ROOT}/results/tables/ST_V22_11_thoracolumbar_received_GCTA.tsv" ]]; then
  V22W="${WORK_DIR}/v22_sparse"; mkdir -p "${V22W}"
  python "${CODE_ROOT}/scripts/prepare_v22_sparse.py" --v22-results "${V22_ROOT}/results" --out-dir "${V22W}"
  Rscript "${CODE_ROOT}/scripts/run_full_coloc.R" \
    "${EX}/full_eQTL_locked_loci.tsv.gz" "${V22W}/v22_locked_locus.tsv" "${V22W}" eQTL \
    "${TMP}/v22_eQTL.tsv" "${TMP}/v22_eQTL_leads.tsv" 20 v22_439_sparse_sensitivity \
    "${CODE_ROOT}/config/preregistered_candidates.tsv"
  Rscript "${CODE_ROOT}/scripts/run_full_coloc.R" \
    "${EX}/full_sQTL_locked_loci.tsv.gz" "${V22W}/v22_locked_locus.tsv" "${V22W}" sQTL \
    "${TMP}/v22_sQTL.tsv" "${TMP}/v22_sQTL_leads.tsv" 20 v22_439_sparse_sensitivity \
    "${CODE_ROOT}/config/preregistered_candidates.tsv"
  python "${CODE_ROOT}/scripts/combine_tsv.py" --out "${TAB}/ST_V23_06_v22_sparse_sensitivity.tsv" "${TMP}/v22_eQTL.tsv" "${TMP}/v22_sQTL.tsv"
else
  printf 'status\tdetail\nNOT_RUN\tV22 summary tables not found\n' > "${TAB}/ST_V23_06_v22_sparse_sensitivity.tsv"
fi
echo "V23_COLOCATION_STAGE_COMPLETE=${TAB}"

