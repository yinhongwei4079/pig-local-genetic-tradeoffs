#!/usr/bin/env bash
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config/config.sh"
activate_project_env
archive="$YORKSHIRE_SCREEN/Supplementary_Fig16_Yorkshire_GWAS.zip"
require_file "$archive"
python "$CODE_ROOT/scripts/inspect_yorkshire_archive.py" --archive "$archive" --out "$OUT_ROOT/results/qc/yorkshire_archive_inventory.tsv"
python "$CODE_ROOT/scripts/extract_yorkshire_candidate_sumstats.py" --archive "$archive" \
  --loci "$CODE_ROOT/config/candidate_loci.tsv" --out-dir "$OUT_ROOT/work/yorkshire/sumstats" \
  --traits BF100,LMA100,D100 \
  --qc "$OUT_ROOT/results/qc/yorkshire_sumstats_extraction.tsv"
python "$CODE_ROOT/scripts/screen_yorkshire_loci.py" --loci "$CODE_ROOT/config/candidate_loci.tsv" \
  --sumstats-dir "$OUT_ROOT/work/yorkshire/sumstats" \
  --out "$OUT_ROOT/results/tables/ST_V15_01_Yorkshire_screen.tsv" \
  --gate "$OUT_ROOT/results/qc/yorkshire_full_download_gate.tsv"
echo "YORKSHIRE_SUMMARY_SCREEN_COMPLETE=$OUT_ROOT/results/tables/ST_V15_01_Yorkshire_screen.tsv"
