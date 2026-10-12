# Cross-trait local genetic architecture in pigs

This repository contains the analysis code accompanying the study of local genetic relationships among feed efficiency, growth and carcass traits in pigs, with focused follow-up of the SSC7 P1L0136 locus and an ABCD4 splice-regulatory haplotype.

The code is arranged in the same order as the Results rather than by development version:

1. `01_discovery_local_correlation` — GWAS harmonisation, LD-score analyses, LAVA local correlations, candidate selection and discovery fine-mapping.
2. `02_component_resolution` — multi-breed signed-LD fine-mapping, conditional analyses and Landrace component resolution.
3. `03_cross_population_validation` — individual-level Duroc analysis, Landrace replication and cross-population synthesis.
4. `04_skeletal_bridge` — prespecified skeletal follow-up, including the independent 439-pig rib and thoracolumbar-vertebra dataset.
5. `05_molecular_qtl` — full PigGTEx eQTL/sQTL extraction, harmonisation, colocalisation and ABCD4 prioritisation.
6. `06_sv_haplotype_sensitivity` — structural-variant, haplotype and recombination sensitivity analyses.
7. `07_figures_tables_manuscript` — publication figures, tables and manuscript assembly.

## Terminology

The manuscript uses **prespecified** or **locked before external follow-up**. Some legacy file names and machine-readable columns contain `frozen`; these names are retained only to preserve compatibility with completed analyses and do not imply that the underlying biological state is immutable.

## Reproduction

Read [`docs/RUN_ORDER.md`](docs/RUN_ORDER.md) for the analysis sequence and [`docs/DATA_AVAILABILITY.md`](docs/DATA_AVAILABILITY.md) for the input manifest. Copy `config/config.template.sh` to a private working location, set paths for your installation and scheduler, and never commit provider-supplied or participant-level data.

The manuscript builder reads two environment variables:

```bash
export P1_ANALYSIS_ROOT=/path/to/PigTradeoff_Project1/analysis
export P1_OUTPUT_DIR=/path/to/publication_output
python 07_figures_tables_manuscript/build_publication_package.py
```

The project was developed for a SLURM-based Linux cluster. Core external tools used by the relevant modules are LAVA, LDSC, coloc, susieR, PLINK, GCTA and Beagle; exact tool invocations are retained in the scripts.

## Data and privacy

No individual-level genotype/phenotype data, signed-LD matrices supplied under collaboration, credentials, access tokens or personal server paths are included. The repository contains code and schemas only. Users must obtain each dataset from the original public repository or data provider and comply with its access terms.

## Citation

Citation details will be added after the manuscript receives a stable preprint or journal identifier.

