#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc);library(optparse)})
o<-parse_args(OptionParser(option_list=list(
  make_option("--coloc",type="character"),make_option("--qtl-dir",type="character"),make_option("--harmonized",type="character"),
  make_option("--ref-bim",type="character"),make_option("--sample-sizes",type="character"),make_option("--out",type="character"),
  make_option("--prefilter-p",type="double",default=1e-5),make_option("--h4",type="double",default=.8),make_option("--seed",type="integer",default=20260907))))
co<-fread(o$coloc);regions<-if("has_shared"%in%names(co))co[has_shared==TRUE]else co[classification%chin%c("shared","shared_only","mixed")]
empty<-data.table(locus=character(),trait=character(),tissue=character(),qtl_type=character(),phenotype_id=character(),n_snps=integer(),
                  pp_h3=numeric(),pp_h4=numeric(),min_qtl_p=numeric(),screen_pass=logical(),screen_method=character(),prior_p12=numeric(),interpretation=character())
if(!nrow(regions)){dir.create(dirname(o$out),recursive=TRUE,showWarnings=FALSE);fwrite(empty,o$out,sep="\t");quit(save="no",status=0)}
ref<-fread(o$`ref-bim`,header=FALSE);setnames(ref,c("CHR","SNP","CM","BP","A1","A2"));ns<-fread(o$`sample-sizes`)
traits<-unique(c(regions$phen1,regions$phen2));gwas<-setNames(lapply(traits,function(t)fread(cmd=paste("zcat",shQuote(file.path(o$harmonized,paste0(t,".lava.tsv.gz")))))),traits)
out<-list()
for(qfile in list.files(o$`qtl-dir`,pattern="candidate.tsv.gz$",full.names=TRUE)){
  q<-fread(cmd=paste("zcat",shQuote(qfile)));eligible<-q[,.(min_p=min(pval_nominal,na.rm=TRUE)),by=.(locus,phenotype_id)][min_p<=o$`prefilter-p`]
  q<-q[eligible,on=.(locus,phenotype_id),nomatch=0];groups<-unique(q[,.(locus,tissue,qtl_type,phenotype_id)])
  for(ii in seq_len(nrow(groups))){z<-groups[ii];qq<-q[locus==z$locus&tissue==z$tissue&qtl_type==z$qtl_type&phenotype_id==z$phenotype_id];reg<-regions[locus==z$locus];if(!nrow(reg))next
    p<-tstrsplit(qq$variant_id,"_",fixed=TRUE);qq[,`:=`(CHR=as.integer(p[[1]]),BP=as.integer(p[[2]]),REF=p[[3]],ALT=p[[4]])]
    rr<-ref[qq,on=.(CHR,BP),nomatch=0];rr[,QBETA:=fifelse(ALT==A1&REF==A2,slope,fifelse(ALT==A2&REF==A1,-slope,NA_real_))];rr<-rr[is.finite(QBETA)&is.finite(slope_se)]
    if(nrow(rr)<50)next
    for(trait in unique(c(reg$phen1,reg$phen2))){gg<-gwas[[trait]][CHR==reg$chr[1]&BP>=reg$start[1]&BP<=reg$stop[1]];m<-merge(gg,rr[,.(SNP,QBETA,QSE=slope_se,QP=pval_nominal,QAF=af)],by="SNP");if(nrow(m)<50)next
      qn<-ns[tissue==z$tissue,N][1];if(!is.finite(qn))stop("Missing PigGTEx sample size for ",z$tissue)
      d1<-list(beta=m$BETA,varbeta=m$SE^2,snp=m$SNP,position=m$BP,MAF=pmin(m$AF,1-m$AF),N=round(median(m$N)),type="quant")
      d2<-list(beta=m$QBETA,varbeta=m$QSE^2,snp=m$SNP,position=m$BP,MAF=pmin(m$QAF,1-m$QAF),N=as.integer(qn),type="quant")
      abf<-tryCatch(coloc.abf(d1,d2,p12=1e-5),error=function(e)NULL);if(is.null(abf))next;s<-as.list(abf$summary)
      out[[length(out)+1]]<-data.table(locus=z$locus,trait,tissue=z$tissue,qtl_type=z$qtl_type,phenotype_id=z$phenotype_id,n_snps=nrow(m),
        pp_h3=s$PP.H3.abf,pp_h4=s$PP.H4.abf,min_qtl_p=min(m$QP),screen_pass=s$PP.H4.abf>=o$h4,screen_method="single_signal_coloc.abf_screen",prior_p12=1e-5,
        interpretation="screening posterior; not a frequentist P value and not BH-adjusted")
    }
  }
}
ans<-if(length(out))rbindlist(out,fill=TRUE)else empty;dir.create(dirname(o$out),recursive=TRUE,showWarnings=FALSE);fwrite(ans,o$out,sep="\t",na="NA")
