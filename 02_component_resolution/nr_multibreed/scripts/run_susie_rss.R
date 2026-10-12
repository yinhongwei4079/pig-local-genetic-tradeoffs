#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(susieR);library(data.table)})
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=2)stop("Usage: run_susie_rss.R input_prefix output_prefix")
v<-fread(paste0(args[1],".variants.tsv"));m<-nrow(v);con<-file(paste0(args[1],".R.f32.bin"),"rb");vals<-readBin(con,what="numeric",n=m*m,size=4,endian="little");close(con);if(length(vals)!=m*m)stop("truncated R matrix");R<-matrix(vals,nrow=m,ncol=m,byrow=TRUE);zcol<-if("z_ld"%in%names(v))"z_ld"else"z_ref";z<-as.numeric(v[[zcol]]);n<-scan(paste0(args[1],".N.txt"),quiet=TRUE)[1];ids<-as.character(v$variant_ID)
fit<-susie_rss(z=z,R=R,n=n,L=10,estimate_residual_variance=FALSE,check_prior=TRUE,max_iter=1000,tol=1e-3)
saveRDS(fit,paste0(args[2],".susie.rds"));pip<-data.table(variant_ID=ids,PIP=fit$pip);setorder(pip,-PIP);fwrite(pip,paste0(args[2],".pip.tsv"),sep="\t");fwrite(as.data.table(summary(fit)$cs),paste0(args[2],".credible_sets.tsv"),sep="\t")
cat(sprintf("SUSIE_COMPLETE=%s converged=%s\n",args[2],fit$converged))
