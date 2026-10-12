#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(susieR)
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: run_susie_diagnostics.R input_prefix breed out_dir")
}
ip <- args[1]
breed <- args[2]
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

v <- fread(paste0(ip, ".variants.tsv"))
m <- nrow(v)
con <- file(paste0(ip, ".R.f32.bin"), "rb")
vals <- readBin(con, "numeric", n = m * m, size = 4, endian = "little")
close(con)
if (length(vals) != m * m) stop("Truncated LD matrix")
R <- matrix(vals, m, m, byrow = TRUE)
z <- if ("z_ld" %in% names(v)) v$z_ld else v$z_ref
n <- scan(paste0(ip, ".N.txt"), quiet = TRUE)[1]

s_null <- estimate_s_rss(z, R, n = n, method = "null-mle")
kr <- kriging_rss(z, R, n = n, s = s_null)
tab <- as.data.table(kr$conditional_dist)
tab[, variant_ID := v$variant_ID]
tab[, BP := v$BP]

z_candidates <- intersect(c("z", "z_obs", "zscore"), names(tab))
lr_candidates <- grep("log.*lr", names(tab), ignore.case = TRUE, value = TRUE)
if (length(z_candidates) > 0 && length(lr_candidates) > 0) {
  zname <- z_candidates[1]
  lrname <- lr_candidates[1]
  flags <- tab[get(lrname) > 2 & abs(get(zname)) > 2]
} else {
  warning("Kriging output lacks recognizable z/logLR columns; writing zero-row flag table")
  flags <- tab[0]
}

fwrite(tab, file.path(out, paste0(breed, ".kriging.tsv")), sep = "\t")
fwrite(flags, file.path(out, paste0(breed, ".kriging_flags.tsv")), sep = "\t")
ggsave(file.path(out, paste0(breed, ".kriging.pdf")), kr$plot, width = 7, height = 6)

summary_tab <- data.table(
  breed = breed,
  n_variants = m,
  n = n,
  s_null_mle = s_null,
  n_kriging_flags = nrow(flags),
  flag_fraction = nrow(flags) / m,
  status = if (s_null < 0.05 && nrow(flags) / m < 0.01) "PASS" else "REVIEW"
)
fwrite(summary_tab, file.path(out, paste0(breed, ".diagnostic_summary.tsv")), sep = "\t")
cat(sprintf("SUSIE_DIAGNOSTIC breed=%s s=%.6g flags=%d/%d status=%s\n",
            breed, s_null, nrow(flags), m, summary_tab$status))
