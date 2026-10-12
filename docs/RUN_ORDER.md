# Analysis order

The repository is intentionally organised by inferential step. Each stage writes new outputs and does not overwrite an earlier stage.

## 1. Discovery and local correlation

- Harmonise trait summary statistics to Sscrofa11.1 and the common LD reference.
- Estimate global heritability/correlation diagnostics.
- Partition the genome into 0.5-, 1- and 2-Mb windows and run LAVA.
- Apply the prespecified local-correlation and colocalisation gates.
- Generate the closed list of five follow-up loci.

## 2. Component resolution

- Audit signed LD for Duroc, Landrace, Yorkshire and Pietrain.
- Run SuSiE-RSS and approximate conditional analyses within P1L0136.
- Compare credible sets, lead distances and residual components among breeds.
- Resolve the independent Landrace BFT regional peak relative to the prespecified discovery coordinate.

## 3. Cross-population validation

- Fit the individual-level Duroc mixed models.
- Analyse the Landrace cohort with a genome-wide sparse-GRM model.
- Harmonise effect alleles before any directional comparison.
- Summarise recurrent regions separately from shared causal components.

## 4. Skeletal bridge

- Apply the locked P1L0136 interval and coordinates to the independent 439-pig dataset.
- Audit allele identity against the supplied Sscrofa11.1 VCF.
- Summarise rib count and thoracolumbar vertebral count association results.
- Run the bidirectional conditional sensitivity analysis and cross-trait effect comparison.

## 5. PigGTEx molecular QTL integration

- Extract complete regional eQTL and sQTL statistics from adipose, liver and muscle.
- Harmonise molecular and trait alleles and remove ambiguous/inconsistent variants.
- Run coloc under the primary and sensitivity priors.
- Prioritise genes only after applying the registered regional, posterior and multiplicity gates.

## 6. Sensitivity analyses

- Evaluate the closed SV set with cross-validation, imputation and conditional mixed models.
- Test two-marker haplotypes and add public recombination context.
- Treat these analyses as sensitivity or negative-validation evidence unless their prespecified gates pass.

## 7. Publication output

Set `P1_ANALYSIS_ROOT` and `P1_OUTPUT_DIR`, then run:

```bash
python 07_figures_tables_manuscript/build_publication_package.py
```

The script builds five main figures, six supplementary figures, the submission manuscript and the integrated review copy.

