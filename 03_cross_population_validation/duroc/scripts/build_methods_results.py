#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evidence", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    x = pd.read_csv(args.evidence, sep="\t")
    tested = x[~x.duroc_replication.str.startswith("not_testable", na=False)]
    strong = x[x.duroc_replication == "strong_region_corrected_replication_lmm_direction_confirmed"]
    regional = x[x.duroc_replication == "two_trait_region_corrected_distinct_leads_lmm_direction_supported"]
    nominal = x[x.duroc_replication == "directional_nominal_replication_lmm_direction_confirmed"]
    text = f"""# JASB v13 public-data extension: Methods and Results draft

## Methods

### Independent Duroc validation

We used the publicly released DeepAnnotation Duroc resource (Zenodo 10.5281/zenodo.15661212), comprising 1,940 animals with whole-genome genotypes and backfat thickness (BF), loin-muscle depth (LMD), and lean-meat percentage (LMP). Genotype and phenotype sample orders were required to match exactly. Variants were retained at minor-allele frequency ≥0.01 and missingness ≤0.05. Population structure was represented by the first ten principal components calculated from a deterministic genome-wide SNP panel, excluding the chromosome under test. Candidate-region associations were fitted for raw phenotypes and repeated after rank-based inverse-normal transformation. Region-wise Bonferroni and Benjamini-Hochberg corrections were reported. The top 50 variants per trait and region, together with the shared bivariate lead, were re-evaluated with a leave-one-chromosome-out linear mixed model. Strong replication required the same shared bivariate lead to pass region-wise Bonferroni correction for both traits and to retain the pre-specified direction in the mixed model. The public release did not include sex, farm, batch, age, or pedigree covariates, so this analysis is explicitly interpreted as genotype-PC/GRM-adjusted public-cohort replication rather than a replacement for the original cohort model. Discovery statistics had coded BFT by -1 so that lower backfat represented a favourable positive direction; Duroc BF is retained on its original scale. We therefore reversed the expected sign for each BFT-LMD or BFT-LMP pair before assessing concordance. The publisher HDF5 documentation does not identify which BIM allele is counted by the dosage; therefore individual signed betas are labelled against the HDF5 dosage rather than assigned to BIM A1. The product of the two trait effects, which is invariant to a simultaneous dosage-allele flip, was used for direction concordance. Because FCR and RFI were unavailable in this cohort, P1L0229 was not considered testable in the independent individual-level analysis.

### Cell-type expression

Processed count matrices from the public longissimus-dorsi single-nucleus RNA-seq dataset GSE279877 and the subcutaneous/visceral adipose matrices from the public pig cell atlas GSE193975 were reanalysed. Nuclei with fewer than 500 counts or 200 detected genes were excluded. Counts were library-size normalised, log transformed, and clustered using highly variable genes and principal components. Cell-type labels were assigned by pre-specified marker panels, with marker-score margins retained as an annotation audit; clusters with a marker-score margin below 0.10 were labelled ambiguous. Candidate-gene expression was summarized as mean log expression and percentage of expressing nuclei per cell type and dataset.

### Functional and structural-variant annotation

Primary credible-set variants and Duroc lead variants were intersected with DeepAnnotation functional SNP classes, conserved porcine regulatory elements, and RNAfold allele-specific energy predictions. Candidate regions and ±10-kb windows around credible-set variants were also intersected with the public 1,060-pig structural-variant catalogue. These overlaps were used for prioritization and were not interpreted as evidence of SV causality by themselves.

## Results

Four of the five prioritized regions were testable in the independent Duroc cohort; P1L0229 was not testable because FCR and RFI were unavailable. {len(strong)} region(s) met the pre-specified same-lead, two-trait region-corrected replication rule; {len(regional)} region(s) had region-corrected evidence for both traits at distinct lead variants with mixed-model direction support; and {len(nominal)} additional region(s) showed nominal direction-concordant support. Distinct-lead regional support was not labelled strong replication. The exact locus-level estimates and sensitivity analyses are reported in the supplementary workbook.

Candidate-gene cell-type expression was evaluated for all mapped symbols carried forward from the v12 mechanism ledger. Structural-variant and regulatory-element intersections were treated as orthogonal prioritization evidence. Final claims were tiered so that statistical support, independent individual-level replication, and mechanistic annotation remained explicitly separated.

## Automatic locus summary

"""
    for r in x.to_dict("records"):
        text += f"- {r['locus']}: Duroc={r['duroc_replication']}; cell signal={r['top_single_cell_signal']}; SVs in region={r['sv_region_n']}; tier={r['jasb_evidence_tier']}.\n"
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(text, encoding="utf-8")
    print(f"METHODS_RESULTS_DRAFT={args.out}")


if __name__ == "__main__": main()
