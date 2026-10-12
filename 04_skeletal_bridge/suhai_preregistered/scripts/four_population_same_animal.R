#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(trailingOnly=TRUE); if(length(a)<2)stop('phenotype.tsv output.tsv')
d<-fread(a[1]); out<-a[2]
req<-c('FID','IID','P1L0136_skeletal_dosage','backfat_depth','thoracic_number','thoracic_length','carcass_straight_length','carcass_oblique_length')
miss<-setdiff(req,names(d)); if(length(miss))stop(paste('Missing',paste(miss,collapse=',')))
covs<-intersect(c('sex','batch','slaughter_age','slaughter_weight'),names(d)); rhs<-paste(c('P1L0136_skeletal_dosage',covs),collapse='+')
traits<-c('backfat_depth','thoracic_number','thoracic_length','carcass_straight_length','carcass_oblique_length')
assoc<-rbindlist(lapply(traits,function(y){m<-lm(as.formula(paste(y,'~',rhs)),d);z<-summary(m)$coef['P1L0136_skeletal_dosage',];data.table(test='genotype_total_effect',outcome=y,mediator='',n=nobs(m),beta=z[1],se=z[2],p=z[4],status='TESTED')}))
meds<-c('thoracic_number','thoracic_length');outs<-c('backfat_depth','carcass_straight_length','carcass_oblique_length')
med<-rbindlist(lapply(meds,function(md)lapply(outs,function(y){
  ma<-lm(as.formula(paste(md,'~',rhs)),d); mb<-lm(as.formula(paste(y,'~P1L0136_skeletal_dosage+',md,'+',paste(covs,collapse='+'))),d)
  aa<-coef(ma)['P1L0136_skeletal_dosage'];bb<-coef(mb)[md];ind<-aa*bb
  data.table(test='same_animal_product_of_coefficients',outcome=y,mediator=md,n=min(nobs(ma),nobs(mb)),beta=ind,se=NA_real_,p=NA_real_,status='ESTIMATE_REQUIRES_BOOTSTRAP_FOR_INFERENCE')
}),fill=TRUE)
fwrite(rbind(assoc,med,fill=TRUE),out,sep='\t')

