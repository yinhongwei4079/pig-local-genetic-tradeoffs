#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) stop("Usage: plot_v22.R RESULT_DIR")
res <- normalizePath(args[[1]], mustWork=TRUE)
tab <- file.path(res, "tables")
fig <- file.path(res, "figures")
dir.create(fig, recursive=TRUE, showWarnings=FALSE)

read0 <- function(name) read.delim(file.path(tab, name), check.names=FALSE, stringsAsFactors=FALSE)
rib <- read0("ST_V22_10_rib_received_GCTA.tsv")
ver <- read0("ST_V22_11_thoracolumbar_received_GCTA.tsv")
target <- read0("ST_V22_02_frozen_marker_results.tsv")
ld <- read0("ST_V22_S1_all_pairwise_LD.tsv")

save_both <- function(stem, width, height, draw) {
  pdf(file.path(fig, paste0(stem, ".pdf")), width=width, height=height, useDingbats=FALSE)
  draw()
  dev.off()
  png(file.path(fig, paste0(stem, ".png")), width=width, height=height, units="in", res=300)
  draw()
  dev.off()
}

save_both("Figure_V22_1_regional_association", 8.2, 6.8, function() {
  old <- par(mfrow=c(2,1), mar=c(3.5,4.3,2.0,1.0), oma=c(1.2,0,0,0), family="sans")
  on.exit(par(old), add=TRUE)
  for (item in list(list(rib, "Rib count", "#1F77B4"), list(ver, "Thoracolumbar vertebral count", "#D55E00"))) {
    d <- item[[1]]; ttl <- item[[2]]; col <- item[[3]]
    y <- -log10(pmax(d$p, .Machine$double.xmin))
    plot(d$bp/1e6, y, pch=16, cex=.75, col=col, xlab="", ylab=expression(-log[10](P)), main=ttl, bty="l")
    abline(h=-log10(0.05/nrow(d)), lty=2, col="#555555")
    abline(v=97.595573, lty=3, col="#7A3E9D", lwd=1.3)
    i <- which.min(d$p)
    points(d$bp[i]/1e6, y[i], pch=21, bg="white", col="black", cex=1.15)
  }
  mtext("SSC7 position (Mb; Sscrofa11.1)", side=1, outer=TRUE, line=.2)
})

xy <- merge(rib[,c("bp","b")], ver[,c("bp","b")], by="bp", suffixes=c("_rib","_vertebra"))
rr <- cor(xy$b_rib, xy$b_vertebra)
save_both("Figure_V22_2_cross_trait_effects", 5.4, 5.0, function() {
  par(mar=c(4.5,4.8,1.2,1.0), family="sans")
  plot(xy$b_rib, xy$b_vertebra, pch=16, cex=.8, col=adjustcolor("#3C8DAD", .8),
       xlab="Rib effect (A1 dosage)", ylab="Thoracolumbar vertebrae effect (A1 dosage)", bty="l")
  abline(a=0,b=1,lty=2,col="#777777")
  legend("topleft", legend=sprintf("Pearson r = %.3f", rr), bty="n")
})

ids <- unique(c(ld$variant1, ld$variant2))
bpmap <- unique(rbind(ld[,c("variant1","bp1")], setNames(ld[,c("variant2","bp2")], c("variant1","bp1"))))
bpmap <- bpmap[match(ids, bpmap$variant1),]
ord <- order(bpmap$bp1); ids <- ids[ord]; bpmap <- bpmap[ord,]
M <- matrix(NA_real_, length(ids), length(ids), dimnames=list(ids,ids))
i <- match(ld$variant1, ids); j <- match(ld$variant2, ids)
M[cbind(i,j)] <- ld$r2; M[cbind(j,i)] <- ld$r2; diag(M) <- 1
save_both("Figure_V22_S1_regional_LD", 7.2, 6.2, function() {
  par(mar=c(4.4,4.7,1.2,4.2), family="sans")
  image(seq_along(ids), seq_along(ids), t(M), col=hcl.colors(100, "Viridis"), zlim=c(0,1), axes=FALSE, xlab="", ylab="")
  at <- unique(round(seq(1,length(ids),length.out=6)))
  axis(1, at=at, labels=sprintf("%.2f", bpmap$bp1[at]/1e6), las=2)
  axis(2, at=at, labels=sprintf("%.2f", bpmap$bp1[at]/1e6), las=2)
  mtext("SSC7 position (Mb)", 1, line=3.1); mtext("SSC7 position (Mb)", 2, line=3.5)
  usr <- par("usr"); x0 <- usr[2]+.03*diff(usr[1:2]); x1 <- usr[2]+.07*diff(usr[1:2])
  yy <- seq(usr[3], usr[4], length.out=101)
  rect(x0, yy[-101], x1, yy[-1], col=hcl.colors(100,"Viridis"), border=NA, xpd=NA)
  text(x1, c(usr[3],usr[4]), c("0","1"), pos=4, xpd=NA); text(x1, mean(usr[3:4]), expression(r^2), pos=4, xpd=NA)
})

f <- target[target$bp == 97595573,]
f <- f[match(c("rib","thoracolumbar_vertebrae"), f$trait),]
save_both("Figure_V22_3_frozen_marker_forest", 7.8, 3.8, function() {
  par(mar=c(4.5,10.5,2.8,1.0), family="sans", cex.axis=.9, cex.lab=.9, cex.main=.9)
  y <- c(2,1); lo <- f$b-1.96*f$se; hi <- f$b+1.96*f$se
  plot(f$b, y, xlim=range(c(lo,hi,0)), ylim=c(.5,2.5), yaxt="n", pch=16,
       xlab="Effect per A1 allele (95% CI)", ylab="", main="Independent 439-pig skeletal validation", bty="l")
  segments(lo,y,hi,y,lwd=1.5); points(f$b,y,pch=16,cex=1.1); abline(v=0,col="#777777")
  axis(2, at=y, labels=c("Rib count","Thoracolumbar vertebrae"), las=1)
})
cat("V22_FIGURES_COMPLETE=", fig, "\n", sep="")
