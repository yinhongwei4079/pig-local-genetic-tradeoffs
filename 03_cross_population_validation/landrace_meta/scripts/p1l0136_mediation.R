#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3) stop("usage: p1l0136_mediation.R INPUT_TSV COVARIATES_COMMA OUT_TSV")
suppressPackageStartupMessages(library(data.table)); set.seed(20260922)
d <- fread(args[1]); covs <- Filter(nzchar,strsplit(args[2],",",fixed=TRUE)[[1]])
G <- "ABCD4_VRTN_dosage"; meds <- intersect(c("rib_number","thoracic_vertebrae","thoracolumbar_vertebrae","carcass_length"),names(d))
outs <- intersect(c("BFT","LMD","LP","LMP"),names(d)); if (!G %in% names(d)) stop("ABCD4_VRTN_dosage missing")
if (!length(meds)||!length(outs)) stop("same-animal skeletal mediator and BF/LMD outcome are required")
ans <- list(); B <- 1000
for (m in meds) for (y in outs) {
  cols <- unique(c(G,m,y,covs)); x <- na.omit(d[,..cols]); n <- nrow(x); if (n<200) next
  fa <- as.formula(paste(m,"~",paste(c(G,covs),collapse="+"))); fb <- as.formula(paste(y,"~",paste(c(G,m,covs),collapse="+")))
  ma <- lm(fa,x); mb <- lm(fb,x); acoef <- coef(ma)[G]; bcoef <- coef(mb)[m]; direct <- coef(mb)[G]
  boots <- replicate(B,{ii<-sample.int(n,n,replace=TRUE); coef(lm(fa,x[ii]))[G]*coef(lm(fb,x[ii]))[m]})
  ci <- quantile(boots,c(.025,.975),na.rm=TRUE)
  ans[[length(ans)+1]] <- data.table(mediator=m,outcome=y,n=n,a=acoef,b=bcoef,indirect=acoef*bcoef,indirect_ci_lower=ci[1],
    indirect_ci_upper=ci[2],direct=direct,mediation_supported=(ci[1]>0|ci[2]<0),bootstrap_n=B,
    interpretation="observational mediation; not proof of molecular causality")
}
fwrite(rbindlist(ans,fill=TRUE),args[3],sep="\t"); cat("P1L0136_MEDIATION_COMPLETE\n")

