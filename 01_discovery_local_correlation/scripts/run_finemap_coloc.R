#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(susieR)
  library(optparse)
})

opts <- parse_args(OptionParser(option_list=list(
  make_option("--pairs", type="character"),
  make_option("--harmonized", type="character"),
  make_option("--ld-dir", type="character"),
  make_option("--out-dir", type="character"),
  make_option("--h4", type="double", default=0.8),
  make_option("--h3", type="double", default=0.8),
  make_option("--seed", type="integer", default=20260907)
)))
dir.create(opts$`out-dir`, recursive=TRUE, showWarnings=FALSE)
pairs <- fread(opts$pairs)
traits <- unique(c(pairs$phen1, pairs$phen2))
sumstats <- setNames(lapply(traits, function(x) {
  fread(cmd=paste("zcat", shQuote(file.path(opts$harmonized,paste0(x,".lava.tsv.gz")))))
}), traits)

safe_numeric <- function(x, default=NA_real_) ifelse(is.finite(as.numeric(x)), as.numeric(x), default)

fit_susie <- function(dat, R, lambda=0.01) {
  R2 <- (1-lambda) * R + lambda * diag(nrow(R))
  dimnames(R2) <- list(dat$SNP, dat$SNP)
  d <- list(beta=dat$BETA, varbeta=dat$SE^2, snp=dat$SNP, MAF=pmin(dat$AF,1-dat$AF),
            position=dat$BP, type="quant", N=round(median(dat$N, na.rm=TRUE)), LD=R2)
  coloc::runsusie(d, maxit=1000, coverage=0.95, L=min(10, max(1, floor(nrow(dat)/100))))
}

extract_cs <- function(fit, trait, locus, lambda) {
  if (is.null(fit$sets$cs) || !length(fit$sets$cs)) return(NULL)
  rbindlist(lapply(seq_along(fit$sets$cs), function(i) {
    idx <- fit$sets$cs[[i]]
    vars <- if (!is.null(fit$variable_names)) fit$variable_names else names(fit$pip)
    data.table(locus=locus, trait=trait, lambda=lambda, component=i,
               SNP=vars[idx], pip=fit$pip[idx])
  }))
}

all_summary <- list(); all_cs <- list(); all_shared <- list(); all_sensitivity <- list()
for (i in seq_len(nrow(pairs))) {
  row <- pairs[i]
  locus <- row$locus
  ids_file <- file.path(opts$`ld-dir`, locus, paste0(locus, ".snplist"))
  ld_file <- file.path(opts$`ld-dir`, locus, paste0(locus, ".ld.gz"))
  if (!file.exists(ids_file) || !file.exists(ld_file)) next
  ids <- fread(ids_file, header=FALSE)[[1]]
  R <- as.matrix(fread(cmd=paste("zcat", shQuote(ld_file)), header=FALSE))
  if (length(ids) != nrow(R) || nrow(R) != ncol(R)) stop("LD dimension mismatch: ", locus)
  keep_region <- function(d) d[CHR==row$chr & BP>=row$start & BP<=row$stop]
  d1 <- keep_region(copy(sumstats[[row$phen1]])); d2 <- keep_region(copy(sumstats[[row$phen2]]))
  common <- Reduce(intersect, list(ids, d1$SNP, d2$SNP))
  if (length(common) < 100) next
  idx <- match(common, ids); Rsub <- R[idx, idx, drop=FALSE]
  d1 <- d1[match(common, SNP)]; d2 <- d2[match(common, SNP)]
  ok <- complete.cases(d1[,.(BETA,SE,N)], d2[,.(BETA,SE,N)])
  d1 <- d1[ok]; d2 <- d2[ok]; Rsub <- Rsub[ok,ok,drop=FALSE]
  if (nrow(d1) < 100) next

  for (lambda in c(0.01, 0.05)) {
    set.seed(opts$seed + i + round(lambda*1000))
    f1 <- tryCatch(fit_susie(d1, Rsub, lambda), error=function(e) NULL)
    f2 <- tryCatch(fit_susie(d2, Rsub, lambda), error=function(e) NULL)
    if (is.null(f1) || is.null(f2)) next
    if (lambda == 0.01) {
      all_cs[[length(all_cs)+1]] <- extract_cs(f1, row$phen1, locus, lambda)
      all_cs[[length(all_cs)+1]] <- extract_cs(f2, row$phen2, locus, lambda)
    }
    for (p12 in c(1e-5, 5e-6)) {
      co <- tryCatch(coloc.susie(f1, f2, p12=p12), error=function(e) NULL)
      if (is.null(co) || is.null(co$summary) || !nrow(co$summary)) next
      sm <- as.data.table(co$summary)
      h4col <- grep("PP.H4", names(sm), value=TRUE)[1]
      h3col <- grep("PP.H3", names(sm), value=TRUE)[1]
      h4 <- max(safe_numeric(sm[[h4col]], 0), na.rm=TRUE)
      h3 <- max(safe_numeric(sm[[h3col]], 0), na.rm=TRUE)
      sens <- data.table(locus=locus, phen1=row$phen1, phen2=row$phen2,
                         lambda=lambda, p12=p12, pp_h4=h4, pp_h3=h3,
                         n_snps=nrow(d1))
      all_sensitivity[[length(all_sensitivity)+1]] <- sens
      if (lambda == 0.01 && p12 == 1e-5) {
        classification <- if (h4 >= opts$h4) "shared" else if (h3 >= opts$h3) "linked" else "uncertain"
        joint <- merge(d1[,.(SNP,BETA1=BETA,P1=P)], d2[,.(SNP,BETA2=BETA,P2=P)], by="SNP")
        lead_snp <- joint[which.min(P1*P2), SNP]
        if (!is.null(co$results) && nrow(co$results)) {
          rr0 <- as.data.table(co$results)
          ppcol <- grep("SNP.PP.H4", names(rr0), value=TRUE)[1]
          snpcol <- intersect(c("snp","SNP"), names(rr0))[1]
          if (length(ppcol) && length(snpcol)) lead_snp <- rr0[which.max(get(ppcol)), get(snpcol)]
        }
        direction <- if (classification != "shared") "not_applicable" else ifelse(
          joint[SNP==lead_snp, BETA1*BETA2][1] > 0, "synergistic", "antagonistic")
        all_summary[[length(all_summary)+1]] <- data.table(
          locus=locus, chr=row$chr, start=row$start, stop=row$stop,
          phen1=row$phen1, phen2=row$phen2, n_snps=nrow(d1),
          pp_h4=h4, pp_h3=h3, classification=classification,
          favourable_direction=direction, lead_shared_snp=lead_snp
        )
        if (!is.null(co$results) && nrow(co$results)) {
          rr <- as.data.table(co$results)
          rr[, `:=`(locus=locus, phen1=row$phen1, phen2=row$phen2)]
          all_shared[[length(all_shared)+1]] <- rr
        }
      }
    }
  }
}

write_safe <- function(x, name) {
  out <- rbindlist(Filter(Negate(is.null), x), fill=TRUE)
  fwrite(out, file.path(opts$`out-dir`, name), sep="\t")
}
write_safe(all_summary, "coloc_summary.tsv")
write_safe(all_cs, "credible_sets.tsv")
write_safe(all_shared, "shared_variant_posterior.tsv")
write_safe(all_sensitivity, "coloc_sensitivity.tsv")
