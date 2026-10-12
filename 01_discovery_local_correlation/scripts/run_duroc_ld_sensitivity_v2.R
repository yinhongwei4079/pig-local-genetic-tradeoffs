#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc);library(optparse)})
o<-parse_args(OptionParser(option_list=list(
  make_option("--pairs",type="character"),make_option("--harmonized",type="character"),
  make_option("--ld-dir",type="character"),make_option("--out",type="character"),
  make_option("--component-out",type="character",default=NULL),make_option("--h4",type="double",default=.8),
  make_option("--h3",type="double",default=.8),make_option("--seed",type="integer",default=20260907))))
set.seed(o$seed);pairs<-unique(fread(o$pairs),by=c("locus","phen1","phen2"))
cache<-new.env(parent=emptyenv());get_trait<-function(t){if(!exists(t,cache,inherits=FALSE))assign(t,fread(cmd=paste("zcat",shQuote(file.path(o$harmonized,paste0(t,".lava.tsv.gz"))))),cache);get(t,cache,inherits=FALSE)}
out<-list();comp<-list();audit<-list()
for(loc in unique(pairs$locus)){
  lp<-pairs[locus==loc];pre<-file.path(o$`ld-dir`,loc,loc);sf<-paste0(pre,".duroc.snplist");lf<-paste0(pre,".duroc.ld.gz")
  if(!file.exists(sf)||!file.exists(lf)){audit[[length(audit)+1]]<-data.table(locus=loc,status="missing_duroc_ld");next}
  ids<-fread(sf,header=FALSE)[[1]];ld<-as.matrix(fread(cmd=paste("zcat",shQuote(lf)),header=FALSE));if(length(ids)!=nrow(ld))stop("Duroc LD dimension mismatch: ",loc)
  traits<-unique(c(lp$phen1,lp$phen2));dat<-setNames(lapply(traits,function(t)get_trait(t)[SNP%in%ids]),traits)
  common<-Reduce(intersect,c(list(ids),lapply(dat,function(x)x$SNP)))
  if(length(common)){al<-lapply(dat,function(x)x[match(common,SNP)]);ok<-Reduce(`&`,lapply(al,function(x)complete.cases(x[,.(BETA,SE,N,AF)])));common<-common[ok]}
  if(length(common)<100){audit[[length(audit)+1]]<-data.table(locus=loc,status="too_few_common_snps",n_snps=length(common));next}
  R<-ld[match(common,ids),match(common,ids),drop=FALSE];R<-.99*R+.01*diag(nrow(R));dimnames(R)<-list(common,common);dat<-lapply(dat,function(x)x[match(common,SNP)])
  fits<-list()
  for(t in traits){d<-dat[[t]];ds<-list(beta=d$BETA,varbeta=d$SE^2,snp=d$SNP,MAF=pmin(d$AF,1-d$AF),N=round(median(d$N,na.rm=TRUE)),type="quant",LD=R)
    fits[[t]]<-tryCatch(runsusie(ds,maxit=1000,L=min(10L,max(1L,floor(nrow(d)/100L)))),error=function(e)e)}
  for(i in seq_len(nrow(lp))){x<-lp[i];f1<-fits[[x$phen1]];f2<-fits[[x$phen2]]
    if(inherits(f1,"error")||inherits(f2,"error")){audit[[length(audit)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,status="susie_failed");next}
    ans<-tryCatch(coloc.susie(f1,f2,p12=1e-5),error=function(e)e)
    if(inherits(ans,"error")||is.null(ans$summary)||!nrow(ans$summary)){audit[[length(audit)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,status="coloc_failed");next}
    summary_raw<-ans$summary;sm<-as.data.table(summary_raw);pair_names<-rownames(summary_raw)
    if(is.null(pair_names)||length(pair_names)!=nrow(sm)||all(pair_names==as.character(seq_len(nrow(sm)))))pair_names<-sprintf("component_pair_%03d",seq_len(nrow(sm)))
    sm[,component_pair:=pair_names];setcolorder(sm,"component_pair");h4c<-grep("PP.H4",names(sm),value=TRUE)[1];h3c<-grep("PP.H3",names(sm),value=TRUE)[1]
    h4<-as.numeric(sm[[h4c]]);h3<-as.numeric(sm[[h3c]]);h4[!is.finite(h4)]<-0;h3[!is.finite(h3)]<-0;b4<-which.max(h4);b3<-which.max(h3)
    shared<-any(h4>=o$h4);linked<-any(h3>=o$h3&h4<o$h4);cls<-if(shared&&linked)"mixed"else if(shared)"shared_only"else if(linked)"linked_only"else"unresolved"
    sm[,`:=`(locus=loc,phen1=x$phen1,phen2=x$phen2,component_index=.I,has_shared_component=h4>=o$h4,has_linked_component=h3>=o$h3&h4<o$h4)];comp[[length(comp)+1]]<-sm
    out[[length(out)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,n_snps=length(common),max_pp_h4_duroc=h4[b4],pp_h3_at_max_h4_duroc=h3[b4],
      shared_component_pair_duroc=sm$component_pair[b4],max_pp_h3_duroc=h3[b3],pp_h4_at_max_h3_duroc=h4[b3],linked_component_pair_duroc=sm$component_pair[b3],
      has_shared_duroc=shared,has_linked_duroc=linked,classification_duroc=cls,ld_shrinkage=.01)
    audit[[length(audit)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,status="completed",n_snps=length(common))
  }
}
ans<-rbindlist(out,fill=TRUE);if(!nrow(ans))ans<-data.table(locus=character(),phen1=character(),phen2=character())
dir.create(dirname(o$out),recursive=TRUE,showWarnings=FALSE);fwrite(ans,o$out,sep="\t",na="NA")
co<-if(length(comp))unique(rbindlist(comp,fill=TRUE))else data.table(locus=character(),phen1=character(),phen2=character())
component_out<-if(is.null(o$`component-out`))sub("\\.tsv$",".components.tsv",o$out)else o$`component-out`;fwrite(co,component_out,sep="\t",na="NA")
fwrite(rbindlist(audit,fill=TRUE),sub("\\.tsv$",".audit.tsv",o$out),sep="\t",na="NA")
