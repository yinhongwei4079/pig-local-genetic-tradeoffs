#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(scales)})
args <- commandArgs(trailingOnly=TRUE)
getarg <- function(k) args[match(k,args)+1]
res <- getarg("--result-dir"); fig <- file.path(res,"figures")
dir.create(file.path(fig,"main"), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(fig,"supplementary"), recursive=TRUE, showWarnings=FALSE)

assoc_all <- fread(file.path(res,"duroc_replication/duroc_candidate_associations.tsv.gz"))
assoc <- assoc_all[scale=="raw"]
assoc[, mlp := -log10(pmax(p, 1e-300))]
p1 <- ggplot(assoc, aes(pos/1e6, mlp, colour=trait)) +
  geom_point(size=.45, alpha=.55) + facet_wrap(~locus, scales="free_x", ncol=2) +
  geom_hline(data=assoc[,.(thr=-log10(.05/.N)),by=.(locus,trait)], aes(yintercept=thr,colour=trait), linetype=2) +
  labs(x="Position (Mb)", y=expression(-log[10](P)), colour="Duroc trait") + theme_bw(base_size=10) +
  theme(panel.grid.minor=element_blank(), legend.position="top")
ggsave(file.path(fig,"main/Figure_J1_Duroc_candidate_region_association.pdf"),p1,width=8.2,height=6.2)

sc <- fread(file.path(res,"single_cell/candidate_gene_celltype_expression.tsv"))
if (nrow(sc)) {
  sc[, display_cell_type := paste(dataset, cell_type, sep=" · ")]
  p2 <- ggplot(sc, aes(gene, display_cell_type, size=pct_expressed, colour=mean_log_expression)) +
    geom_point() + scale_size_continuous(range=c(1,8), labels=percent_format()) +
    scale_colour_viridis_c(option="C") + labs(x=NULL,y=NULL,size="Expressing nuclei",colour="Mean log expression") +
    theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_line(colour="grey92"))
  ggsave(file.path(fig,"main/Figure_J2_candidate_celltype_expression.pdf"),p2,width=8.2,height=5.2)
}

ev <- fread(file.path(res,"integrated/JASB_candidate_evidence.tsv"))
rep_long <- ev[, .(locus, variable="duroc_replication",
  present=grepl("^(strong_region_corrected_replication|two_trait_region_corrected_distinct_leads|directional_nominal_replication)", duroc_replication))]
numeric_evidence <- c("single_cell_expression_support_n", "functional_candidate_variant_n",
  "conserved_candidate_variant_n", "sv_region_n", "sv_near_credible_n")
num_long <- rbindlist(lapply(numeric_evidence, function(v) {
  data.table(locus=ev$locus, variable=v,
             present=!is.na(ev[[v]]) & as.numeric(ev[[v]]) > 0)
}))
long <- rbindlist(list(rep_long, num_long), use.names=TRUE)
p3 <- ggplot(long,aes(variable,locus,fill=present)) + geom_tile(colour="white") +
  scale_fill_manual(values=c(`TRUE`="#2A9D8F",`FALSE`="#E9ECEF"),guide="none") +
  scale_x_discrete(labels=c(duroc_replication="Duroc replication",single_cell_expression_support_n="Cell-type expression",
    functional_candidate_variant_n="Functional class",conserved_candidate_variant_n="Conserved element",
    sv_region_n="Regional SV",sv_near_credible_n="SV near credible SNP")) +
  labs(x=NULL,y=NULL) + theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=35,hjust=1),panel.grid=element_blank())
ggsave(file.path(fig,"main/Figure_J3_public_evidence_matrix.pdf"),p3,width=8.2,height=4.2)

# Supplementary sensitivity: raw-scale and inverse-normal P values should tell
# the same regional story without being numerically identical.
raw <- assoc_all[scale=="raw",.(locus,trait,snp,p_raw=p)]
int <- assoc_all[scale=="INT",.(locus,trait,snp,p_int=p)]
sens <- merge(raw,int,by=c("locus","trait","snp"))
if (nrow(sens)>100000) sens <- sens[seq(1,.N,length.out=100000)]
sens[,`:=`(mlp_raw=-log10(pmax(p_raw,1e-300)),mlp_int=-log10(pmax(p_int,1e-300)))]
ps1 <- ggplot(sens,aes(mlp_raw,mlp_int,colour=trait)) + geom_point(size=.35,alpha=.35) +
  geom_abline(slope=1,intercept=0,linetype=2) + facet_wrap(~locus,scales="free",ncol=2) +
  labs(x=expression(-log[10](P)[raw]),y=expression(-log[10](P)[INT]),colour="Duroc trait") +
  theme_bw(base_size=10) + theme(legend.position="top",panel.grid.minor=element_blank())
ggsave(file.path(fig,"supplementary/Figure_SJ1_raw_vs_INT.pdf"),ps1,width=8.2,height=6.2)

audit <- fread(file.path(res,"single_cell/cluster_annotation_audit.tsv"))
audit[,cluster_label:=paste0(dataset," · C",cluster," · ",cell_type)]
ps2 <- ggplot(audit,aes(reorder(cluster_label,marker_margin),marker_margin,
                        fill=annotation_confidence)) +
  geom_col() + coord_flip() + facet_wrap(~dataset,scales="free_y") +
  scale_fill_manual(values=c(low="#D95F02",moderate="#E6AB02",high="#1B9E77")) +
  labs(x=NULL,y="Top-minus-second marker score",fill="Annotation confidence") +
  theme_bw(base_size=9) + theme(panel.grid.major.y=element_blank(),legend.position="top")
ggsave(file.path(fig,"supplementary/Figure_SJ2_cell_annotation_audit.pdf"),ps2,width=8.2,height=8.0)

rep <- fread(file.path(res,"duroc_replication/duroc_region_replication.tsv"),fill=TRUE)
fwrite(rep,file.path(res,"tables/ST_J1_Duroc_region_replication.tsv"),sep="\t")
fwrite(ev,file.path(res,"tables/Table_J1_JASB_candidate_evidence.tsv"),sep="\t")
