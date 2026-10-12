#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
[[ $# -eq 4 ]] || { echo "usage: run_landrace_gwas.sh EXTRACT_DIR PHENO_CSV OUT_DIR LOCKED_LOCI" >&2; exit 2; }
extract=$1; pheno=$2; out=$3; locked=$4; mkdir -p "$out"
bed=$(find "$extract" -type f -name '*.bed' -size +0c | head -1 || true)
[[ -n "$bed" ]] || { echo -e "dataset\tstatus\nLandrace_5923\tNOT_TESTABLE_NO_PLINK_BED" > "$out/status.tsv"; exit 0; }
prefix=${bed%.bed}; [[ -s "$prefix.bim" && -s "$prefix.fam" ]] || { echo "PLINK trio incomplete" >&2; exit 1; }
plink2_bin=$(command -v plink2 || true); gcta_bin=$(command -v gcta64 || command -v gcta || true)
[[ -n "$plink2_bin" ]] || { echo "Required executable missing: plink2" >&2; exit 1; }
[[ -n "$gcta_bin" ]] || { echo "Required executable missing: gcta64 or gcta" >&2; exit 1; }
echo "PLINK2_BIN=$plink2_bin"
echo "GCTA_BIN=$gcta_bin"
python "$SCRIPT_DIR/prepare_landrace_pheno.py" --phenotype "$pheno" --fam "$prefix.fam" --out-prefix "$out/Landrace"
# The public BIM uses "." for every variant ID. Assign deterministic IDs
# before GCTA; otherwise duplicate/missing IDs make downstream joins unsafe.
"$plink2_bin" --bfile "$prefix" --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 100 missing \
  --maf 0.01 --geno 0.05 --mind 0.05 --hwe 1e-6 midp --make-bed \
  --out "$out/Landrace.qc" --threads "${SLURM_CPUS_PER_TASK:-8}"
"$gcta_bin" --bfile "$out/Landrace.qc" --make-grm --out "$out/Landrace.grm" --thread-num "${SLURM_CPUS_PER_TASK:-8}"
"$gcta_bin" --grm "$out/Landrace.grm" --make-bK-sparse 0.05 --out "$out/Landrace.sparse"
"$gcta_bin" --bfile "$out/Landrace.qc" --grm-sparse "$out/Landrace.sparse" --fastGWA-mlm \
  --pheno "$out/Landrace.pheno.tsv" --covar "$out/Landrace.covar.tsv" --out "$out/Landrace.BFT" --thread-num "${SLURM_CPUS_PER_TASK:-8}"
python - "$out/Landrace.BFT.fastGWA" "$locked" "$out/Landrace.BFT.locked.tsv" <<'PY'
import sys,pandas as pd
d=pd.read_csv(sys.argv[1],sep=r'\s+'); l=pd.read_csv(sys.argv[2],sep='\t'); out=[]
for _,r in l.iterrows():
    if r.trait1!='BFT' and r.trait2!='BFT': continue
    x=d[(d.CHR.astype(str)==str(r.chr))&d.POS.between(r.start,r.end)].copy()
    if len(x): out.append(x.assign(locus=r.locus,cohort='Landrace_5923',breed='Landrace',trait='BFT'))
z=pd.concat(out,ignore_index=True) if out else pd.DataFrame()
z.to_csv(sys.argv[3],sep='\t',index=False)
PY
echo "LANDRACE_FASTGWA_COMPLETE=$out/Landrace.BFT.locked.tsv"
