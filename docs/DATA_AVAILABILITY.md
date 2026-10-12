# Data availability and expected inputs

## Public inputs

- PigGTEx genotype, expression, eQTL, sQTL and fine-mapping resources, subject to the data portal's release and access terms.
- Published porcine GWAS summary statistics used for discovery and external comparison.
- Public Duroc and Landrace genotype/phenotype resources described in the manuscript and their source publications.
- Public structural-variant, recombination-map, QTL and single-cell resources cited in the manuscript.

## Provider-supplied inputs

- Multi-breed number-of-ribs summary statistics and signed LD matrices supplied by Zhe Zhang and colleagues, College of Animal Sciences, Zhejiang University.
- Independent 439-pig regional genotype and skeletal-trait summaries supplied by Hao Sun and colleagues, College of Animal Science, Jilin University.

Provider-supplied files are not redistributed here. Their use remains subject to the providers' approval, original ethics statements and collaboration terms.

## Minimum schemas

GWAS summary statistics require chromosome, base-pair position, effect allele, other allele where available, effect estimate, standard error or variance, P value, sample size and allele frequency when available. Signed-LD matrices require a matching ordered variant list and Pearson correlation matrix. Individual-level analyses require PLINK-format genotypes, phenotype/covariate tables and, where applicable, a GRM or sufficient genome-wide variants to build one.

## Repository policy

Only analysis code, configuration templates and non-sensitive schemas belong in this repository. Raw genotypes, phenotypes, signed-LD matrices, provider summary files and intermediate results must remain outside the Git working tree.

