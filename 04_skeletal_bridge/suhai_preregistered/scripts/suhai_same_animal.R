#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(trailingOnly=TRUE);d<-fread(a[1]);out<-a[2]
cov_nr<-intersect(c('PC1','PC2',grep('^(Sex|Batch)_',names(d),value=TRUE)),names(d))
cov_cl<-intersect(c('PC1','PC2','CT'),names(d))
f0<-as.formula(paste('CL~',paste(c(cov_cl),collapse='+')))
f1<-as.formula(paste('CL~NR+',paste(c(cov_cl),collapse='+')))
m0<-lm(f0,d);m1<-lm(f1,d);co<-summary(m1)$coefficients
r<-data.table(test='NR_association_with_CL_same_animals',n=nobs(m1),beta=co['NR','Estimate'],se=co['NR','Std. Error'],p=co['NR','Pr(>|t|)'],model=paste(deparse(f1),collapse=''),interpretation='phenotypic_bridge_not_genetic_mediation')
fwrite(r,out,sep='\t')

