#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(LAVA);library(data.table);library(optparse);library(parallel)})
o<-parse_args(OptionParser(option_list=list(make_option("--ref-prefix",type="character"),make_option("--loci",type="character"),make_option("--info",type="character"),make_option("--overlap",type="character"),make_option("--out-prefix",type="character"),make_option("--univ-threshold",type="double"),make_option("--threads",type="integer",default=4),make_option("--seed",type="integer",default=20260907))))
stopifnot(file.exists(paste0(o$`ref-prefix`,".bed")),is.finite(o$`univ-threshold`),o$`univ-threshold`>0)
loci<-read.loci(o$loci);input<-process.input(o$info,o$overlap,o$`ref-prefix`)
analyse_one<-function(i){set.seed(o$seed+i);loc<-tryCatch(process.locus(loci[i,],input),error=function(e)NULL);if(is.null(loc))return(NULL);info<-data.frame(locus=loc$id,chr=loc$chr,start=loc$start,stop=loc$stop,n.snps=loc$n.snps,n.pcs=loc$K);ans<-tryCatch(run.univ.bivar(loc,univ.thresh=o$`univ-threshold`),error=function(e)NULL);if(is.null(ans))return(NULL);list(univ=if(!is.null(ans$univ))cbind(info,ans$univ)else NULL,bivar=if(!is.null(ans$bivar))cbind(info,ans$bivar)else NULL)}
res<-mclapply(seq_len(nrow(loci)),analyse_one,mc.cores=max(1L,min(o$threads,detectCores())));univ<-rbindlist(lapply(res,`[[`,"univ"),fill=TRUE);bivar<-rbindlist(lapply(res,`[[`,"bivar"),fill=TRUE)
if(nrow(univ))fwrite(univ,paste0(o$`out-prefix`,".univ.tsv"),sep="\t")else fwrite(data.table(locus=character()),paste0(o$`out-prefix`,".univ.tsv"),sep="\t")
if(nrow(bivar)){bivar[,subset_q:=p.adjust(p,method="BH")];fwrite(bivar,paste0(o$`out-prefix`,".bivar.tsv"),sep="\t")}else fwrite(data.table(locus=character()),paste0(o$`out-prefix`,".bivar.tsv"),sep="\t")
fwrite(data.table(n_subset_loci=nrow(loci),univ_threshold=o$`univ-threshold`,processed_univ=uniqueN(univ$locus),processed_bivar=uniqueN(bivar$locus)),paste0(o$`out-prefix`,".meta.tsv"),sep="\t")
