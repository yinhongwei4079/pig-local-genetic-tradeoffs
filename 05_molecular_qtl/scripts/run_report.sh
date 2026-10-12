#!/usr/bin/env bash
set -euo pipefail
source "${CODE_ROOT}/config/config.sh"
activate_project_env
python "${CODE_ROOT}/scripts/integrate_results.py" --result-dir "${RESULT_DIR}" --work-dir "${WORK_DIR}"
Rscript "${CODE_ROOT}/scripts/plot_v23.R" "${RESULT_DIR}"
python "${CODE_ROOT}/scripts/build_workbook.py" --result-dir "${RESULT_DIR}"
python "${CODE_ROOT}/scripts/validate_v23.py" --result-dir "${RESULT_DIR}"
echo "V23_PIPELINE_COMPLETE=$(date -Iseconds)"
echo "V23_RESULT_DIR=${RESULT_DIR}"

