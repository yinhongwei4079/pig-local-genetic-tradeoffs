#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(optparse)})
opts <- parse_args(OptionParser(option_list=list(make_option("--analysis-root",type="character"))))
res <- file.path(opts$`analysis-root`,"results"); out <- file.path(res,"manuscript")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
req <- function(x){p<-file.path(res,x);if(!file.exists(p))stop("Missing required result: ",p);fread(p)}
qc<-req("qc/harmonization_qc.tsv"); h2qc<-req("global/heritability_qc.tsv")
rg<-req("global/global_rg.tsv"); lava<-req("local/lava_1000000.bivar.tsv")
co<-req("coloc/coloc_summary.tsv"); qtl<-req("regulatory/qtl_coloc_screen.tsv")
rep<-req("replication/pigbiobank_locus_replication.tsv")
duroc_path<-file.path(res,"coloc/duroc_ld_sensitivity.tsv")
duroc<-if(file.exists(duroc_path)&&file.info(duroc_path)$size>0)fread(duroc_path)else data.table()
ntr<-if("analysis_role"%in%names(qc))sum(qc$analysis_role=="primary")else nrow(qc)
qc_primary<-if("analysis_role"%in%names(qc))qc[analysis_role=="primary"]else qc
raw<-sum(qc_primary$raw_variants); matched<-sum(qc_primary$matched_reference)
valid_rg<-if("rg_interpretable"%in%names(rg))sum(rg$rg_interpretable%in%TRUE,na.rm=T)else sum(is.finite(rg$rg)&is.finite(rg$se),na.rm=T)
sig_rg<-if("p"%in%names(rg)&&valid_rg>0){x<-if("rg_interpretable"%in%names(rg))rg[rg_interpretable%in%TRUE]else rg[is.finite(rg$rg)&is.finite(rg$se)];sum(p.adjust(x$p,"BH")<.05,na.rm=T)}else 0
sig_local<-sum(lava$q<=.05,na.rm=T); nloci<-uniqueN(lava[q<=.05]$locus)
nshared<-sum(co$classification=="shared"); nlinked<-sum(co$classification=="linked")
nant<-sum(co$favourable_direction=="antagonistic"); nsyn<-sum(co$favourable_direction=="synergistic")
nqtl<-if(nrow(qtl))sum(qtl$pp_h4>=.8,na.rm=T)else 0
nrep<-if(nrow(rep))sum(rep$min_p < .05/pmax(1,nrow(rep)),na.rm=T)else 0
nstable<-if(nrow(duroc))sum(duroc$classification_duroc=="shared",na.rm=T)else 0

methods <- c(
"# Materials and methods",
"",
"## Study design and preregistered trait directions",
"We analysed publicly available pig GWAS summary statistics to distinguish favourable pleiotropy from antagonistic pleiotropy and nearby separable signals. The primary panel comprised feed conversion ratio, residual feed intake, average daily gain, backfat thickness, loin muscle depth, lean percentage and intramuscular fat. Effects were transformed before cross-trait analysis so that positive values represented the preregistered favourable direction. FCR, RFI and backfat effects were multiplied by -1; ADG, LMD, lean percentage and IMF retained their reported direction. The IMF definition reflects a meat-quality objective and must not be interpreted as unlimited directional selection.",
"",
"## Summary-statistic quality control and allele harmonisation",
"Coordinates were restricted to autosomes 1-18 on Sscrofa11.1. Variants with invalid positions, non-positive standard errors, allele frequency outside 0.01-0.99 or invalid P values were removed. A/T and C/G SNPs were excluded because cross-resource strand orientation could not be resolved reliably without a source-matched frequency panel. Remaining variants were joined to the PigGTEx muscle PLINK reference by chromosome, position and allele pair, including strand complements. Effect estimates and frequencies were flipped when the reported effect allele corresponded to reference A2. Duplicate reference variants retained the record with the smallest P value and standard error.",
"",
"## LD reference and global genetic correlation",
"PigGTEx muscle genotypes were filtered to autosomal variants with minor-allele frequency at least 0.01, variant missingness at most 0.05 and sample missingness at most 0.10. LD scores were calculated within 1 Mb using LDSC. Pairwise genetic correlations were estimated by cross-trait LD score regression. Cross-trait intercepts and univariate intercepts were assembled into a sampling-correlation matrix for analyses involving overlapping AlphaDB traits.",
"",
"## Local genetic correlation",
"LAVA was run with the PigGTEx muscle reference and non-overlapping 0.5, 1 and 2 Mb loci. The 1 Mb partition was primary. Bivariate local correlation was evaluated only when both traits passed a Bonferroni-adjusted local univariate signal threshold. Bivariate P values were controlled by the Benjamini-Hochberg procedure. Positive local correlation denotes genetic synergy after favourable-direction transformation; negative local correlation denotes antagonism.",
"",
"## Fine mapping and colocalisation",
"Candidate regions comprised FDR-significant 1 Mb LAVA loci and genome-wide significant GWAS regions, expanded by 500 kb and merged when overlapping. Region-specific LD matrices were calculated from PigGTEx muscle genotypes. SuSiE-RSS was fitted with up to 10 effects and 95% credible sets. Coloc-SuSiE compared signal components using a shared prior of 1e-5. PP.H4 at least 0.80 defined a shared signal; PP.H3 at least 0.80 in the absence of H4 support defined distinct linked signals. Sensitivity analyses used shared prior 5e-6 and LD shrinkage 0.01 or 0.05. For an independent LD-panel check, only candidate-locus variants were extracted from the public DeepAnnotation HDF5 matrix of 1,940 Duroc pigs, matched by position and allele pair, oriented to the PigGTEx effect allele and re-analysed with LD shrinkage 0.01. A shared signal was considered LD-stable only when PP.H4 remained at least 0.80 in this second panel.",
"",
"## Regulatory evidence and external replication",
"Full PigGTEx cis-eQTL and cis-sQTL statistics from muscle, adipose, liver and hypothalamus were scanned once and subset to candidate regions. Single-signal coloc was used only as a screening statistic, while overlap with released PigGTEx SuSiE posterior probabilities and credible sets supplied multi-signal support. F2 muscle significant eQTL/sQTL were used for exact credible-set variant and direction support, not as full colocalisation data. PigBiobank P-only GWAS were used to test regional signal recurrence without assigning effect direction.",
"",
"## Reproducibility",
"All thresholds, input paths, software versions and conda package specifications were written to the analysis provenance directory. The workflow used fixed random seed 20260907 and did not overwrite source files."
)
writeLines(methods,file.path(out,"Methods.md"),useBytes=TRUE)

if(nshared>0){
  interpretation<-sprintf("Among the tested candidate trait-region pairs, %d met the preregistered shared-signal threshold; %d were synergistic and %d antagonistic after favourable-direction harmonisation.",nshared,nsyn,nant)
}else{
  interpretation<-"No candidate trait-region pair met the preregistered shared-signal threshold. The primary interpretation is therefore that the available public data do not establish antagonistic pleiotropy at the specified posterior threshold."
}
fmt <- function(x) format(round(x),big.mark=",",scientific=FALSE,trim=TRUE)
results <- c(
"# Results",
"",
"## Data retention and global genetic structure",
sprintf("The preregistered panel contained %d signed traits. Across traits, %s source records were evaluated and %s variants remained after quality control and alignment to the PigGTEx muscle reference.",ntr,fmt(raw),fmt(matched)),
sprintf("Cross-trait LDSC evaluated %d trait pairs; %d met the preregistered interpretability criteria and %d of those passed FDR 0.05. Uninterpretable estimates were retained as QC records rather than treated as null genetic correlations.",nrow(rg),valid_rg,sig_rg),
if(valid_rg==0)"No global genetic-correlation estimate passed interpretability QC because SNP-heritability support was non-positive or weak and/or intercepts were abnormal. Global rg therefore provides no usable directional evidence in this data set; this is not evidence that the true correlations are zero."else"QC-passing global genetic correlations are reported with their standard errors and FDR-adjusted evidence.",
"",
"## Local genetic synergy and antagonism",
sprintf("The primary 1 Mb LAVA analysis produced %s estimable bivariate locus-trait tests. %s tests across %d loci passed FDR 0.05.",fmt(nrow(lava)),fmt(sig_local),nloci),
"The sign of local correlation is expressed on the favourable scale, so positive estimates support synergy and negative estimates support antagonism. Concordance across the 0.5, 1 and 2 Mb partitions is reported as a sensitivity analysis rather than as independent replication.",
"",
"## Shared versus separable signals",
interpretation,
sprintf("A further %d candidate comparisons supported distinct linked signals (PP.H3 at least 0.80), indicating potential resolution through haplotype or recombination-based selection rather than unavoidable pleiotropic cost.",nlinked),
sprintf("Using the independent 1,940-Duroc LD panel, %d candidate comparisons retained PP.H4 at least 0.80. Candidates lacking Duroc support or adequate matched variants were flagged as LD-sensitive rather than promoted as robust shared signals.",nstable),
"",
"## Regulatory and external evidence",
sprintf("PigGTEx regulatory screening identified %d GWAS-QTL comparisons with PP.H4 at least 0.80. These screening results were interpreted jointly with released PigGTEx SuSiE credible-set overlap and not as independent causal proofs.",nqtl),
sprintf("PigBiobank P-only data provided Bonferroni-significant regional recurrence for %d locus-trait combinations. Because these files lack signed effects, recurrence does not establish favourable or antagonistic direction.",nrep),
"",
"## Interpretation boundary",
"The results distinguish statistical sharing from nearby signals under two public LD references. They do not estimate realised selection response in a population carrying all traits, and they do not establish a structural variant or cell type mechanism; those questions are reserved for the second part of the project."
)
writeLines(results,file.path(out,"Results.md"),useBytes=TRUE)

writeLines(c(
"# Figure legends","",
"**Figure 1. Input retention after allele harmonisation.** Variant counts before filtering, after validity and palindromic-SNP filters, and after matching to the PigGTEx muscle LD reference.",
"**Figure 2. Global genetic correlation QC.** Cross-trait LDSC estimates for the preregistered signed trait panel. Pairs failing heritability or numerical interpretability QC are displayed as missing, not as zero correlation.",
"**Figure 3. Local trade-off map.** LAVA local genetic correlations across 1 Mb Sscrofa11.1 loci; signs refer to favourable trait directions.",
"**Figure 4. Shared versus separable signals.** Coloc-SuSiE posterior support for a shared signal (H4) versus distinct linked signals (H3).",
"**Figure 5. Regulatory mechanisms.** PigGTEx tissue and molecular-QTL screening support at prioritised loci.",
"**Figure 6. Evidence-ranked breeding interpretation.** Candidate loci classified for prioritisation, index balancing, recombination targeting, LD sensitivity or unresolved status.",
"",
"**Supplementary Figure S1. Reference matching.** Fraction of source records aligned to the PigGTEx muscle reference.",
"**Supplementary Figure S2. Trait Manhattan plots.** Genome-wide association profiles after harmonisation.",
"**Supplementary Figure S3. LAVA window sensitivity.** Local-correlation estimates across 0.5, 1 and 2 Mb partitions.",
"**Supplementary Figure S4. Credible-set size.** Distribution of SuSiE 95% credible-set sizes.",
"**Supplementary Figure S5. Prior and shrinkage sensitivity.** PP.H4 estimates under alternative shared priors and LD shrinkage values.",
"**Supplementary Figure S6. PigBiobank recurrence.** Regional minimum P values in public p-only scans.",
"**Supplementary Figure S7. F2 molecular-QTL support.** Direction of released significant F2 muscle eQTL/sQTL effects overlapping credible sets.",
"**Supplementary Figure S8. PigGTEx QTL screening.** Distribution of screening PP.H4 across tissues and QTL classes.",
"**Supplementary Figure S9. Independent LD-panel sensitivity.** Comparison of coloc-SuSiE PP.H4 using PigGTEx and 1,940-Duroc LD matrices."
),file.path(out,"Figure_legends.md"))
writeLines(c(
"# Table legends","",
"**Table 1. Prioritised loci.** Fine-mapping, colocalisation, local-correlation and QTL evidence used for breeding interpretation.",
"**Supplementary Tables 1-13.** Data and SNP-heritability QC, global and local genetic correlation, credible sets, GWAS-GWAS and GWAS-QTL colocalisation, PigGTEx fine-map overlap, PigBiobank regional recurrence, F2 support, prior/LD sensitivity and the independent Duroc LD-panel audit."
),file.path(out,"Table_legends.md"))
