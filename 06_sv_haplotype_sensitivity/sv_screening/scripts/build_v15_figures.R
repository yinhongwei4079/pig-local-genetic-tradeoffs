#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(trailingOnly=TRUE)
root <- args[match("--root", args)+1]
tab <- file.path(root, "results", "tables")
fig <- file.path(root, "results", "figures", "main")
dir.create(fig, recursive=TRUE, showWarnings=FALSE)

screen_path <- file.path(tab, "ST_V15_01_Yorkshire_screen.tsv")
if (file.exists(screen_path)) {
  x <- fread(screen_path)[status == "TESTED"]
  z <- melt(x[, .(locus, BF100=shared_p1, LMA100=shared_p2)], id.vars="locus", variable.name="trait", value.name="p")
  z[, logp := -log10(as.numeric(p))]
  g <- ggplot(z, aes(logp, reorder(locus, logp), color=trait, shape=trait)) + geom_point(size=3) +
    labs(x=expression(-log[10](P)~at~best~shared~position), y=NULL) + theme_bw(base_size=11) +
    theme(legend.position="top")
  ggsave(file.path(fig, "Figure_V15_1_Yorkshire_replication.pdf"), g, width=8, height=4)
}

cv_path <- file.path(tab, "ST_V15_03_SV_imputation_CV.tsv")
if (file.exists(cv_path)) {
  x <- fread(cv_path); x[, label := paste(locus, sv_id, sep=" | ")]
  g <- ggplot(x, aes(reorder(label, imputation_r2_median), imputation_r2_median, color=imputation_pass)) +
    geom_point(size=2.8) + geom_hline(yintercept=.8, linetype=2, color="#D55E00") + coord_flip() +
    scale_color_manual(values=c(`TRUE`="#0072B2", `FALSE`="#999999")) +
    labs(x=NULL, y=expression("5-fold median dosage "*r^2)) + theme_bw(base_size=10)
  ggsave(file.path(fig, "Figure_V15_2_SV_imputation_validation.pdf"), g, width=8, height=max(4, .25*nrow(x)+2))
}

mech_path <- file.path(tab, "ST_V15_04_SV_mechanism_validation.tsv")
if (file.exists(mech_path)) {
  x <- unique(fread(mech_path)[scale == "raw"], by=c("locus","sv_id","trait"))
  metrics <- c("imputation_pass","association_pass","sv_independent_of_lead","lead_explained_by_sv","regulatory_support")
  z <- melt(x, id.vars=c("locus","sv_id","trait"), measure.vars=metrics, variable.name="gate", value.name="pass")
  z[, candidate := paste(locus, sv_id, trait, sep=" | ")]
  z[, pass := as.integer(as.logical(pass))]
  g <- ggplot(z, aes(gate, candidate, fill=factor(pass))) + geom_tile(color="white") +
    scale_fill_manual(values=c(`0`="#E5E5E5", `1`="#0072B2"), name="Pass") +
    labs(x=NULL,y=NULL) + theme_bw(base_size=9) + theme(axis.text.x=element_text(angle=35,hjust=1))
  ggsave(file.path(fig, "Figure_V15_3_SV_mechanism_gates.pdf"), g, width=9, height=max(4, .24*length(unique(z$candidate))+2))
}
cat("V15_FIGURES_COMPLETE=", fig, "\n", sep="")
