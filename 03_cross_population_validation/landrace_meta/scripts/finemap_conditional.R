#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5) stop("usage: finemap_conditional.R SUMSTATS LD_MATRIX SNPLIST OUT_PREFIX L")
sumfile <- args[1]; ldfile <- args[2]; snpfile <- args[3]; out <- args[4]; L <- as.integer(args[5])
suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("susieR", quietly=TRUE)) stop("susieR is required in the existing project environment")
s <- fread(sumfile); R <- as.matrix(fread(ldfile, header=FALSE)); ids <- fread(snpfile, header=FALSE)[[1]]
need <- c("SNP","BETA","SE","N"); if (length(setdiff(need,names(s)))) stop("sumstats must contain SNP/BETA/SE/N")
s <- s[match(ids,SNP),]; ok <- complete.cases(s[,..need])
s <- s[ok]; R <- R[ok,ok,drop=FALSE]; R <- (R+t(R))/2; diag(R) <- 1
if (nrow(s)<50) stop("fewer than 50 aligned variants")
z <- s$BETA/s$SE; n <- round(median(s$N)); fit <- susieR::susie_rss(z=z,R=R,n=n,L=L,coverage=0.95,estimate_residual_variance=FALSE)
pip <- data.table(SNP=s$SNP,pip=fit$pip); cs <- susieR::susie_get_cs(fit,coverage=0.95,Xcorr=R)
pip[, credible_set := NA_integer_]
if (length(cs$cs)) for (i in seq_along(cs$cs)) pip[cs$cs[[i]],credible_set:=i]
pip[, in_credible_set := !is.na(credible_set)]; fwrite(pip,paste0(out,".susie.tsv"),sep="\t")
lead <- unique(unlist(cs$cs)); cond <- list()
for (j in seq_along(z)) {
  S <- setdiff(lead,j); if (!length(S)) next
  A <- R[S,S,drop=FALSE] + diag(1e-6,length(S)); r <- R[j,S,drop=FALSE]
  mu <- as.numeric(r %*% solve(A,z[S])); v <- 1-as.numeric(r %*% solve(A,t(r)))
  zc <- if (v>1e-8) (z[j]-mu)/sqrt(v) else NA_real_
  cond[[length(cond)+1]] <- data.table(SNP=s$SNP[j],z_marginal=z[j],z_conditional=zc,p_conditional=2*pnorm(-abs(zc)),conditioned_on=paste(s$SNP[S],collapse=";"))
}
fwrite(rbindlist(cond,fill=TRUE),paste0(out,".conditional.tsv"),sep="\t")
cat(sprintf("FINEMAP_CONDITIONAL_COMPLETE variants=%d credible_sets=%d\n",nrow(s),length(cs$cs)))

