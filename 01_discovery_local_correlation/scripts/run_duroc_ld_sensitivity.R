#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(coloc); library(optparse)})
o <- parse_args(OptionParser(option_list=list(
  make_option("--pairs",type="character"), make_option("--harmonized",type="character"),
  make_option("--ld-dir",type="character"), make_option("--out",type="character"),
  make_option("--h4",type="double",default=.8), make_option("--h3",type="double",default=.8),
  make_option("--seed",type="integer",default=20260907)
)))
set.seed(o$seed)
pairs <- fread(o$pairs)
read_trait <- function(t) fread(cmd=paste("zcat",shQuote(file.path(o$harmonized,paste0(t,".lava.tsv.gz")))))
cache <- new.env(parent=emptyenv())
get_trait <- function(t){if(!exists(t,cache,inherits=FALSE))assign(t,read_trait(t),cache);get(t,cache,inherits=FALSE)}
out <- list(); k <- 0L
for(i in seq_len(nrow(pairs))){
  x <- pairs[i]; pre <- file.path(o$`ld-dir`,x$locus,x$locus)
  sf <- paste0(pre,".duroc.snplist"); lf <- paste0(pre,".duroc.ld.gz")
  if(!file.exists(sf)||!file.exists(lf)) next
  ids <- fread(sf,header=FALSE)$V1; if(length(ids)<100) next
  ld <- as.matrix(fread(lf,header=FALSE)); rownames(ld)<-colnames(ld)<-ids
  a <- get_trait(x$phen1)[SNP%in%ids]; b <- get_trait(x$phen2)[SNP%in%ids]
  z <- merge(a,b,by="SNP",suffixes=c(".1",".2")); z <- z[match(ids,SNP),]; z <- z[complete.cases(BETA.1,SE.1,BETA.2,SE.2)]
  if(nrow(z)<100) next
  R <- ld[z$SNP,z$SNP,drop=FALSE]; R <- .99*R + .01*diag(nrow(R))
  d1 <- list(beta=z$BETA.1,varbeta=z$SE.1^2,snp=z$SNP,MAF=pmin(z$AF.1,1-z$AF.1),N=median(z$N.1,na.rm=TRUE),type="quant",LD=R)
  d2 <- list(beta=z$BETA.2,varbeta=z$SE.2^2,snp=z$SNP,MAF=pmin(z$AF.2,1-z$AF.2),N=median(z$N.2,na.rm=TRUE),type="quant",LD=R)
  ans <- tryCatch({s1<-runsusie(d1,L=min(10,nrow(R)-1));s2<-runsusie(d2,L=min(10,nrow(R)-1));coloc.susie(s1,s2,p12=1e-5)},error=function(e)NULL)
  if(is.null(ans)) next
  sm <- as.data.table(ans$summary); if(!nrow(sm)) next
  best <- sm[which.max(PP.H4.abf)]
  h4 <- as.numeric(best$PP.H4.abf); h3 <- as.numeric(best$PP.H3.abf)
  cls <- ifelse(h4>=o$h4,"shared",ifelse(h3>=o$h3,"linked","unresolved"))
  k<-k+1L;out[[k]]<-data.table(locus=x$locus,phen1=x$phen1,phen2=x$phen2,n_snps=nrow(z),
    pp_h3_duroc=h3,pp_h4_duroc=h4,classification_duroc=cls,ld_shrinkage=.01)
}
ans <- if(length(out)) rbindlist(out,fill=TRUE) else data.table(locus=character(),phen1=character(),phen2=character(),
  n_snps=integer(),pp_h3_duroc=numeric(),pp_h4_duroc=numeric(),classification_duroc=character(),ld_shrinkage=numeric())
dir.create(dirname(o$out),recursive=TRUE,showWarnings=FALSE);fwrite(ans,o$out,sep="\t")
