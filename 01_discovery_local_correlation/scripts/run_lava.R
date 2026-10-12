#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(LAVA)
  library(data.table)
  library(optparse)
  library(parallel)
})

opts <- parse_args(OptionParser(option_list=list(
  make_option("--ref-prefix", type="character"),
  make_option("--loci", type="character"),
  make_option("--info", type="character"),
  make_option("--overlap", type="character"),
  make_option("--out-prefix", type="character"),
  make_option("--threads", type="integer", default=4),
  make_option("--seed", type="integer", default=20260907)
)))

stopifnot(file.exists(paste0(opts$`ref-prefix`, ".bed")))
loci <- read.loci(opts$loci)
input <- process.input(opts$info, opts$overlap, opts$`ref-prefix`)
univ_threshold <- 0.05 / nrow(loci)

analyse_one <- function(i) {
  set.seed(opts$seed + i)
  locus <- tryCatch(process.locus(loci[i,], input), error=function(e) NULL)
  if (is.null(locus)) return(NULL)
  info <- data.frame(locus=locus$id, chr=locus$chr, start=locus$start,
                     stop=locus$stop, n.snps=locus$n.snps, n.pcs=locus$K)
  ans <- tryCatch(run.univ.bivar(locus, univ.thresh=univ_threshold), error=function(e) NULL)
  if (is.null(ans)) return(NULL)
  list(
    univ=if (!is.null(ans$univ)) cbind(info, ans$univ) else NULL,
    bivar=if (!is.null(ans$bivar)) cbind(info, ans$bivar) else NULL
  )
}

res <- mclapply(seq_len(nrow(loci)), analyse_one,
                mc.cores=max(1L, min(opts$threads, detectCores())))
univ <- rbindlist(lapply(res, `[[`, "univ"), fill=TRUE)
bivar <- rbindlist(lapply(res, `[[`, "bivar"), fill=TRUE)
if (nrow(univ)) fwrite(univ, paste0(opts$`out-prefix`, ".univ.tsv"), sep="\t")
if (nrow(bivar)) {
  bivar[, q := p.adjust(p, method="BH")]
  fwrite(bivar, paste0(opts$`out-prefix`, ".bivar.tsv"), sep="\t")
}
meta <- data.table(n_loci=nrow(loci), univ_threshold=univ_threshold,
                   processed_univ=uniqueN(univ$locus), processed_bivar=uniqueN(bivar$locus))
fwrite(meta, paste0(opts$`out-prefix`, ".meta.tsv"), sep="\t")

