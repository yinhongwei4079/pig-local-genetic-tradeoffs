#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(trailingOnly=TRUE)
root <- args[[1]]
t <- file.path(root, "results", "tables")
f <- file.path(root, "results", "figures")
dir.create(f, recursive=TRUE, showWarnings=FALSE)

x <- fread(file.path(t, "ST_V17_08_multiple_testing.tsv"))
x[, label := paste0(locus, "\n", sub("^pp_", "", candidate_sv))]
x[, trait := factor(trait, levels=c("BF", "LMP"))]
x[, y := -log10(p)]
p1 <- ggplot(x, aes(label, y, colour=trait, shape=global_bonf_significant)) +
  geom_hline(yintercept=-log10(0.05/8), linetype=2, colour="firebrick") +
  geom_point(size=3, position=position_dodge(width=.45)) +
  scale_shape_manual(values=c(`TRUE`=16, `FALSE`=1)) +
  labs(x=NULL, y=expression(-log[10](italic(P))), colour="Trait", shape="Bonferroni") +
  theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=35, hjust=1))

ld <- fread(file.path(t, "ST_V17_02b_LD_summary.tsv"))
ldm <- melt(ld, id.vars=c("locus", "sv_id", "panel"),
            measure.vars=c("max_primary_cs_r2", "max_duroc_cs_r2"),
            variable.name="credible_set", value.name="max_r2")
ldm[, label := paste0(locus, "\n", sub("^pp_", "", sv_id))]
p2 <- ggplot(ldm, aes(label, max_r2, fill=credible_set)) +
  geom_col(position="dodge") + facet_wrap(~panel, ncol=1) +
  coord_cartesian(ylim=c(0,1)) +
  labs(x=NULL, y=expression("Maximum "*r^2), fill="Credible set") +
  theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=35, hjust=1))

ggsave(file.path(f, "Figure_V17A_remaining4_SV_association.pdf"), p1, width=9, height=5.5)
ggsave(file.path(f, "Figure_V17B_remaining4_SV_LD.pdf"), p2, width=9, height=7)
cat("V17_FIGURES_COMPLETE=", f, "\n", sep="")

