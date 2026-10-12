#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc);library(susieR)})
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=6)stop("Usage: run_multisignal_coloc_optional.R <aligned.tsv.gz> <ld.rds> <ld.ids.tsv> <gwas_N> <molqtl_N> <out.tsv>")
x<-fread(args[1]);R<-readRDS(args[2]);ids<-fread(args[3],header=FALSE)[[1]];n1<-as.numeric(args[4]);n2<-as.numeric(args[5]);out<-args[6]
req<-c("snp_key","gwas_beta","gwas_se","molqtl_beta","molqtl_se")
if(!all(req%in%names(x)))stop("Aligned input missing: ",paste(setdiff(req,names(x)),collapse=","))
idx<-match(ids,x$snp_key);keep<-which(!is.na(idx));R<-R[keep,keep,drop=FALSE];z<-x[idx[keep]]
if(nrow(z)<100)stop("Fewer than 100 variants overlap the tissue-matched signed LD")
if(max(abs(R-t(R)),na.rm=TRUE)>1e-6)stop("LD matrix is not symmetric")
diag(R)<-1
fit1<-susie_rss(z=z$gwas_beta/z$gwas_se,R=R,n=n1,L=min(10,nrow(z)-1),estimate_residual_variance=FALSE)
fit2<-susie_rss(z=z$molqtl_beta/z$molqtl_se,R=R,n=n2,L=min(10,nrow(z)-1),estimate_residual_variance=FALSE)
cc<-coloc.susie(fit1,fit2)
ans<-as.data.table(cc$summary);ans[,`:=`(n_variants=nrow(z),gwas_converged=fit1$converged,molqtl_converged=fit2$converged,method="coloc.susie_tissue_matched_signed_LD")]
fwrite(ans,out,sep="\t");cat(sprintf("V23_MULTISIGNAL_COLOC=%s rows=%d\n",out,nrow(ans)))

