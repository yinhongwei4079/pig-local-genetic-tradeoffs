#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) stop("usage: build_v16_figure.R V16_OUT_ROOT")
root <- args[[1]]
tab <- file.path(root, "results/tables")
out <- file.path(root, "results/figures")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
ld <- fread(file.path(tab, "ST_V16_01_APBB3_SV_regional_LD.tsv"))
assoc <- fread(file.path(tab, "ST_V16_04_Duroc_APBB3_SV_association.tsv"))

p1 <- ggplot(ld, aes(x=pos/1e6, y=r2, colour=panel)) +
  geom_point(size=.45, alpha=.45) +
  geom_vline(xintercept=141.940037, linetype=2) +
  scale_colour_manual(values=c(GVM_all_pigs="#376795", GVM_LargeWhite="#d95f02")) +
  labs(x="SSC2 position (Mb)", y=expression(r^2), colour=NULL,
       title="A  APBB3 candidate SV regional LD") +
  theme_classic(base_size=10) + theme(legend.position="top")

pdf(file.path(out, "Figure_V16_APBB3_SV_mechanism.pdf"), width=8, height=7)
print(p1)
if (nrow(assoc)) {
  z <- assoc[scale == "raw" & model == "SV_marginal"]
  p2 <- ggplot(z, aes(x=trait, y=beta)) +
    geom_hline(yintercept=0, colour="grey60") +
    geom_errorbar(aes(ymin=beta-1.96*se, ymax=beta+1.96*se), width=.12) +
    geom_point(size=2.5, colour="#6a3d9a") +
    labs(x=NULL, y="SV ALT-dosage effect (95% CI)",
         title="B  Duroc LOCO-LMM association") + theme_classic(base_size=10)
  print(p2)
} else {
  plot.new(); text(.5, .5, "Duroc association not testable")
}
dev.off()
ggsave(file.path(out, "Figure_V16_APBB3_SV_LD.png"), p1, width=8, height=4, dpi=300)
cat("V16_FIGURE_COMPLETE=", out, "\n", sep="")
