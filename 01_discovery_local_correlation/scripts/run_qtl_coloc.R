#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(coloc); library(optparse)})
opts <- parse_args(OptionParser(option_list=list(
  make_option("--coloc", type="character"),
  make_option("--qtl-dir", type="character"),
  make_option("--harmonized", type="character"),
  make_option("--ref-bim", type="character"),
  make_option("--sample-sizes", type="character"),
  make_option("--out", type="character"),
  make_option("--prefilter-p", type="double", default=1e-5),
  make_option("--seed", type="integer", default=20260907)
)))

coloc_regions <- fread(opts$coloc)[classification=="shared"]
if (!nrow(coloc_regions)) {
  fwrite(data.table(locus=character(),trait=character(),tissue=character(),qtl_type=character(),
                    phenotype_id=character(),n_snps=integer(),pp_h3=numeric(),pp_h4=numeric(),
                    min_qtl_p=numeric(),screen_method=character(),q=numeric()),
         opts$out, sep="\t")
  quit(save="no", status=0)
}
ref <- fread(opts$`ref-bim`, header=FALSE)
setnames(ref, c("CHR","SNP","CM","BP","A1","A2"))
sample_sizes <- fread(opts$`sample-sizes`)
traits <- unique(c(coloc_regions$phen1, coloc_regions$phen2))
gwas <- setNames(lapply(traits, function(t) fread(cmd=paste("zcat",shQuote(file.path(opts$harmonized,paste0(t,".lava.tsv.gz")))))), traits)
qfiles <- list.files(opts$`qtl-dir`, pattern="candidate.tsv.gz$", full.names=TRUE)
out <- list(); k <- 0

for (qfile in qfiles) {
  q <- fread(cmd=paste("zcat", shQuote(qfile)))
  eligible <- q[,.(min_p=min(pval_nominal,na.rm=TRUE)),by=.(locus,phenotype_id)][min_p<=opts$`prefilter-p`]
  q <- q[eligible,on=.(locus,phenotype_id),nomatch=0]
  groups <- unique(q[,.(locus,tissue,qtl_type,phenotype_id)])
  for (ii in seq_len(nrow(groups))) {
    z <- groups[ii]
    qq <- q[locus==z$locus & tissue==z$tissue & qtl_type==z$qtl_type & phenotype_id==z$phenotype_id]
    if (min(qq$pval_nominal, na.rm=TRUE) > opts$`prefilter-p`) next
    reg <- coloc_regions[locus==z$locus]
    if (!nrow(reg)) next
    parts <- tstrsplit(qq$variant_id, "_", fixed=TRUE)
    qq[, `:=`(CHR=as.integer(parts[[1]]), BP=as.integer(parts[[2]]),
              REF=parts[[3]], ALT=parts[[4]])]
    rr <- ref[qq, on=.(CHR,BP), nomatch=0]
    rr[, QBETA := fifelse(ALT==A1 & REF==A2, slope,
                   fifelse(ALT==A2 & REF==A1, -slope, NA_real_))]
    rr <- rr[is.finite(QBETA) & is.finite(slope_se)]
    if (nrow(rr) < 50) next
    for (trait in unique(c(reg$phen1, reg$phen2))) {
      gg <- gwas[[trait]][CHR==reg$chr[1] & BP>=reg$start[1] & BP<=reg$stop[1]]
      m <- merge(gg, rr[,.(SNP,QBETA,QSE=slope_se,QP=pval_nominal,QAF=af)], by="SNP")
      if (nrow(m) < 50) next
      d1 <- list(beta=m$BETA, varbeta=m$SE^2, snp=m$SNP, position=m$BP,
                 MAF=pmin(m$AF,1-m$AF), N=round(median(m$N)), type="quant")
      qn <- sample_sizes[tissue==z$tissue, N][1]
      if (!is.finite(qn)) stop("Missing PigGTEx sample size for ", z$tissue)
      d2 <- list(beta=m$QBETA, varbeta=m$QSE^2, snp=m$SNP, position=m$BP,
                 MAF=pmin(m$QAF,1-m$QAF), N=as.integer(qn), type="quant")
      abf <- tryCatch(coloc.abf(d1,d2,p12=1e-5), error=function(e) NULL)
      if (is.null(abf)) next
      sm <- as.list(abf$summary)
      k <- k+1
      out[[k]] <- data.table(locus=z$locus, trait=trait, tissue=z$tissue,
                             qtl_type=z$qtl_type, phenotype_id=z$phenotype_id,
                             n_snps=nrow(m), pp_h3=sm$PP.H3.abf, pp_h4=sm$PP.H4.abf,
                             min_qtl_p=min(m$QP), screen_method="coloc.abf")
    }
  }
}
ans <- rbindlist(out, fill=TRUE)
if (nrow(ans)) {
  ans[, q := p.adjust(1-pp_h4, method="BH")]
} else {
  ans <- data.table(locus=character(),trait=character(),tissue=character(),qtl_type=character(),
                    phenotype_id=character(),n_snps=integer(),pp_h3=numeric(),pp_h4=numeric(),
                    min_qtl_p=numeric(),screen_method=character(),q=numeric())
}
fwrite(ans, opts$out, sep="\t")
