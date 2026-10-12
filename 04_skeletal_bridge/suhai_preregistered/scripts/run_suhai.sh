#!/usr/bin/env bash
set -euo pipefail
source "${CODE_ROOT}/config/config.sh"
activate_project_env
command -v plink2 >/dev/null || { echo 'plink2 missing' >&2; exit 1; }

WD="${WORK_DIR}/suhai"; OUT="${RESULT_DIR}/suhai"; mkdir -p "${WD}" "${OUT}"
python "${CODE_ROOT}/scripts/prepare_suhai.py" --zip "${SUHAI_ZIP}" --out-dir "${WD}"
PFX="${WD}/SHZ_impute_513_QC"; REGION="${WD}/P1L0136"
plink2 --bfile "${PFX}" --chr 7 --from-bp "${P1L0136_START}" --to-bp "${P1L0136_END}" --maf 0.01 --geno 0.10 --mind 0.10 --make-bed --out "${REGION}"

for trait in NR CL; do
  plink2 --bfile "${REGION}" \
    --pheno "${WD}/${trait}.pheno.tsv" --pheno-name "${trait}" \
    --covar "${WD}/${trait}.covar.tsv" --covar-variance-standardize \
    --glm hide-covar omit-ref \
    --out "${OUT}/${trait}"
done

Rscript "${CODE_ROOT}/scripts/suhai_same_animal.R" "${WD}/Suhai_combined.tsv" "${OUT}/Suhai_NR_CL_same_animal.tsv"
python "${CODE_ROOT}/scripts/summarize_suhai.py" --assoc-dir "${OUT}" --bim "${REGION}.bim" --out-dir "${OUT}"
echo "SUHAI_STAGE_COMPLETE=${OUT}"

