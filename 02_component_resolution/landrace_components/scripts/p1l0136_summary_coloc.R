#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=2)stop('usage: p1l0136_summary_coloc.R PAIR_MANIFEST OUT_TSV')
suppressPackageStartupMessages({library(data.table);library(coloc)})
man<-fread(args[1]);ans<-list()

for(i in seq_len(nrow(man))){
 r<-man[i]
 if(!file.exists(r$file1)||!file.exists(r$file2)){
   ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,status='WAITING_FILE');next
 }
 a<-fread(r$file1);b<-fread(r$file2);need<-c('SNP','BETA','SE','N','EAF')
 if(length(setdiff(need,names(a)))||length(setdiff(need,names(b)))){
   ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,status='BLOCKED_SCHEMA');next
 }
 x<-merge(a[,..need],b[,..need],by='SNP',suffixes=c('1','2'))
 x<-x[complete.cases(x)&EAF1>0&EAF1<1&EAF2>0&EAF2<1&SE1>0&SE2>0]
 if(nrow(x)<100){
   ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=nrow(x),status='BLOCKED_FEWER_THAN_100_SNPS');next
 }
 d1<-list(beta=x$BETA1,varbeta=x$SE1^2,N=median(x$N1),MAF=x$EAF1,type='quant',snp=x$SNP)
 d2<-list(beta=x$BETA2,varbeta=x$SE2^2,N=median(x$N2),MAF=x$EAF2,type='quant',snp=x$SNP)
 have_ld<-'ld_file'%in%names(man)&&'ld_ids'%in%names(man)&&!is.na(r$ld_file)&&!is.na(r$ld_ids)&&nzchar(r$ld_file)&&nzchar(r$ld_ids)&&file.exists(r$ld_file)&&file.exists(r$ld_ids)
 if(have_ld){
   ids<-fread(r$ld_ids,header=FALSE)[[1]];R<-as.matrix(fread(r$ld_file,header=FALSE))
   if(nrow(R)!=length(ids)||ncol(R)!=length(ids)){
     ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=nrow(x),method='coloc_susie',status='BLOCKED_LD_DIMENSIONS');next
   }
   common<-intersect(ids,x$SNP)
   if(length(common)<100){
     ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=length(common),method='coloc_susie',status='BLOCKED_LD_OVERLAP');next
   }
   xi<-x[match(common,SNP)];ii<-match(common,ids);RR<-R[ii,ii,drop=FALSE];RR<-(RR+t(RR))/2;diag(RR)<-1
   d1<-list(beta=xi$BETA1,varbeta=xi$SE1^2,N=median(xi$N1),MAF=xi$EAF1,type='quant',snp=xi$SNP,LD=RR)
   d2<-list(beta=xi$BETA2,varbeta=xi$SE2^2,N=median(xi$N2),MAF=xi$EAF2,type='quant',snp=xi$SNP,LD=RR)
   z<-tryCatch(coloc.susie(runsusie(d1),runsusie(d2)),error=function(e)e)
   if(inherits(z,'error')){
     ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=length(common),method='coloc_susie',status='BLOCKED_SUSIE_ERROR',detail=conditionMessage(z));next
   }
   sm<-as.data.table(z$summary);h4<-if('PP.H4.abf'%in%names(sm))sm[['PP.H4.abf']] else numeric()
   h3<-if('PP.H3.abf'%in%names(sm))sm[['PP.H3.abf']] else numeric()
   ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=length(common),method='coloc_susie',signal_pairs=nrow(sm),max_PPH3=if(length(h3))max(h3,na.rm=TRUE)else NA_real_,max_PPH4=if(length(h4))max(h4,na.rm=TRUE)else NA_real_,shared_signal_pairs=if(length(h4))sum(h4>=.8,na.rm=TRUE)else 0,status='PASS',interpretation=ifelse(length(h4)&&any(h4>=.8,na.rm=TRUE),'shared_signal','not_shared_or_underpowered'))
 } else {
   z<-coloc.abf(dataset1=d1,dataset2=d2);q<-as.list(z$summary)
   ans[[length(ans)+1]]<-data.table(cohort=r$cohort,trait1=r$trait1,trait2=r$trait2,n_snps=nrow(x),method='coloc_abf_single_signal',signal_pairs=1,max_PPH3=q$PP.H3.abf,max_PPH4=q$PP.H4.abf,shared_signal_pairs=as.integer(q$PP.H4.abf>=.8),status='PASS_SENSITIVITY_ONLY',interpretation=ifelse(q$PP.H4.abf>=.8,'shared_signal_single_signal_model','not_shared_or_underpowered'))
 }
}
fwrite(rbindlist(ans,fill=TRUE),args[2],sep='\t')
cat('P1L0136_SUMMARY_COLOC_COMPLETE\n')
