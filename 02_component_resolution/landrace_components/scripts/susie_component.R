#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=6) stop('usage: susie_component.R SUMSTATS LD_BIN4 LD_VARS OUT_PREFIX COMPONENT_ID LOCUS')
suppressPackageStartupMessages({library(data.table);library(susieR)})
sumfile<-args[1];ldfile<-args[2];varfile<-args[3];out<-args[4];component<-args[5];locus<-args[6]
s<-fread(sumfile);ids<-fread(varfile,header=FALSE)[[1]];m<-length(ids)
if(m!=nrow(s))stop(sprintf('LD variant count %d != summary rows %d',m,nrow(s)))
if(!identical(as.character(ids),as.character(s$SNP))){
 idx<-match(ids,s$SNP)
 if(anyNA(idx))stop(sprintf('%d LD variants absent from summary statistics',sum(is.na(idx))))
 s<-s[idx]
}
con<-file(ldfile,'rb');vals<-readBin(con,what='numeric',n=m*m,size=4,endian='little');close(con)
if(length(vals)!=m*m)stop(sprintf('LD binary has %d values; expected %d',length(vals),m*m))
R<-matrix(vals,nrow=m,ncol=m,byrow=TRUE)
R[!is.finite(R)]<-0;R<-(R+t(R))/2;diag(R)<-1
z<-s$BETA/s$SE;n<-as.integer(round(median(s$N,na.rm=TRUE)))
fit<-susie_rss(z=z,R=R,n=n,L=10,coverage=.95,estimate_residual_variance=FALSE,max_iter=1000)
pip<-data.table(component_id=component,locus=locus,SNP=s$SNP,CHR=s$CHR,BP=s$BP,A1=s$A1,A2=s$A2,BETA=s$BETA,SE=s$SE,P=s$P,pip=fit$pip,cs_id=NA_integer_)
csrows<-list()
if(length(fit$sets$cs))for(i in seq_along(fit$sets$cs)){
 idx<-fit$sets$cs[[i]];pip[idx,cs_id:=i];purity<-NA_real_
 if(!is.null(fit$sets$purity)){
  pur<-as.data.table(fit$sets$purity)
  if(nrow(pur)>=i){
   hit<-intersect(c('min.abs.corr','min_abs_corr','min.abs.corr.sq'),names(pur))
   if(length(hit))purity<-as.numeric(pur[[hit[1]]][i])else{
    num<-names(pur)[vapply(pur,is.numeric,logical(1))]
    if(length(num))purity<-as.numeric(pur[[num[1]]][i])
   }
  }
 }
 csrows[[length(csrows)+1]]<-data.table(component_id=component,locus=locus,cs_id=i,coverage=.95,n_variants=length(idx),min_abs_corr=purity,lead_snp=pip$SNP[idx[which.max(pip$pip[idx])]],lead_pip=max(pip$pip[idx]),variants=paste(pip$SNP[idx],collapse=';'))
}
pip[,in_credible_set:=!is.na(cs_id)];fwrite(pip,paste0(out,'.susie.tsv'),sep='\t')
csout<-if(length(csrows))rbindlist(csrows,fill=TRUE)else data.table(component_id=character(),locus=character(),cs_id=integer(),coverage=numeric(),n_variants=integer(),min_abs_corr=numeric(),lead_snp=character(),lead_pip=numeric(),variants=character())
fwrite(csout,paste0(out,'.cs.tsv'),sep='\t')
cat(sprintf('SUSIE_COMPONENT_COMPLETE component=%s variants=%d cs=%d converged=%s\n',component,nrow(s),length(fit$sets$cs),fit$converged))
