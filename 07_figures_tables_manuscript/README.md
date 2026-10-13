# Figures, tables and manuscript assembly

`build_publication_package.py` reads audited tables beneath `P1_ANALYSIS_ROOT` and writes the submission manuscript, review copy, main figures and supplementary figures to `P1_OUTPUT_DIR`. The script uses the publication terminology **prespecified** even where a legacy machine-readable input column still contains `frozen`.

`build_figures_cns_v3.py` rebuilds the five main and six supplementary figures at a 183-mm final width with a fixed color/shape grammar, embedded vector fonts and 600-dpi TIFF exports. It reads `P1_ANALYSIS_ROOT` and writes to `P1_FIGURE_OUTPUT` (default: `publication_figures_cns_v3`).

```bash
export P1_ANALYSIS_ROOT=/path/to/PigTradeoff_Project1/analysis
export P1_FIGURE_OUTPUT=/path/to/publication_figures_cns_v3
python 07_figures_tables_manuscript/build_figures_cns_v3.py
```

The result-oriented titles and manuscript-ready legends are in `FIGURE_LEGENDS_CNS_v3.md`; `FIGURE_QC_REPORT_CN.md` records the panel-by-panel scientific and visual audit.


