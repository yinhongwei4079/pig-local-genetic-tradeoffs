#!/usr/bin/env bash
set -euo pipefail
source "${CODE_ROOT}/config/config.sh"
activate_project_env
OUT="${WORK_DIR}/extracted"
mkdir -p "${OUT}"
python "${CODE_ROOT}/scripts/extract_full_molqtl.py" \
  --root "${MOLQTL_ROOT}" \
  --manifest "${CODE_ROOT}/config/molecular_files.tsv" \
  --loci "${CODE_ROOT}/config/locked_loci.tsv" \
  --candidates "${CODE_ROOT}/config/preregistered_candidates.tsv" \
  --gtf "${GTF}" \
  --out-dir "${OUT}"
cp -f "${OUT}/ST_V23_02_extraction_qc.tsv" "${RESULT_DIR}/tables/ST_V23_02_extraction_qc.tsv"

