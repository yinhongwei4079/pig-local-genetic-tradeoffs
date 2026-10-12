#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2) stop("usage: p1l0136_summary_coloc.R PAIR_MANIFEST OUT_TSV")
suppressPackageStartupMessages({library(data.table);library(coloc)})
man <- fread(args[1]); out <- list()
for (i in seq_len(nrow(man))) {
  r<-man[i]; if (!file.exists(r$file1)||!file.exists(r$file2)) next
  a<-fread(r$file1); b<-fread(r$file2); need<-c("SNP","BETA","SE","N","EAF")
  if (length(setdiff(need,names(a)))||length(setdiff(need,names(b)))) next
  x<-merge(a[,..need],b[,..need],by="SNP",suffixes=c("1","2")); x<-x[complete.cases(x)&EAF1>0&EAF1<1&EAF2>0&EAF2<1]
  if(nrow(x)<100) next
  z<-coloc.abf(dataset1=list(beta=x$BETA1,varbeta=x$SE1^2,N=median(x$N1),MAF=x$EAF1,type="quant",snp=x$SNP),
               dataset2=list(beta=x$BETA2,varbeta=x$SE2^2,N=median(x$N2),MAF=x$EAF2,type="quant",snp=x$SNP))
  q<-as.list(z$summary); out[[length(out)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=nrow(x),PPH4=q$PP.H4.abf,PPH3=q$PP.H3.abf,
    interpretation=ifelse(q$PP.H4.abf>=.8,"shared_signal","not_shared_or_underpowered"))
}
fwrite(rbindlist(out,fill=TRUE),args[2],sep="\t"); cat("P1L0136_SUMMARY_COLOC_COMPLETE\n")

