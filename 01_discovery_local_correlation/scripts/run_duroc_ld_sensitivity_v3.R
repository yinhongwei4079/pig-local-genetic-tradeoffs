#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc);library(susieR);library(optparse)})
o<-parse_args(OptionParser(option_list=list(
  make_option("--pairs",type="character"),make_option("--harmonized",type="character"),
  make_option("--ld-dir",type="character"),make_option("--out",type="character"),
  make_option("--component-out",type="character"),make_option("--credible-out",type="character"),
  make_option("--audit-out",type="character"),make_option("--h4",type="double",default=.8),
  make_option("--h3",type="double",default=.8),make_option("--seed",type="integer",default=20260918))))
set.seed(o$seed);pairs<-unique(fread(o$pairs),by=c("locus","phen1","phen2"))
cache<-new.env(parent=emptyenv())
get_trait<-function(t){
  if(!exists(t,cache,inherits=FALSE)){
    p<-file.path(o$harmonized,paste0(t,".lava.tsv.gz"));if(!file.exists(p))stop("Missing harmonized trait: ",p)
    assign(t,fread(cmd=paste("zcat",shQuote(p))),cache)
  }
  get(t,cache,inherits=FALSE)
}
component_number<-function(nm,i){
  if(is.null(nm)||is.na(nm)||!nzchar(nm))return(as.integer(i))
  z<-suppressWarnings(as.integer(gsub("[^0-9]","",nm)));ifelse(is.na(z),as.integer(i),z)
}
extract_cs<-function(fit,trait,locus){
  cs<-fit$sets$cs;if(is.null(cs)||!length(cs))return(NULL)
  vars<-if(!is.null(fit$variable_names))fit$variable_names else names(fit$pip)
  nms<-names(cs)
  rbindlist(lapply(seq_along(cs),function(i){
    idx<-cs[[i]];cmp<-component_number(if(length(nms)>=i)nms[i] else NA_character_,i)
    data.table(locus=locus,trait=trait,component=cmp,cs_name=if(length(nms)>=i)nms[i] else paste0("L",cmp),
               SNP=vars[idx],pip=as.numeric(fit$pip[idx]),cs_size=length(idx))
  }),fill=TRUE)
}
component_hit<-function(fit,idx){
  if(is.na(idx)||idx<1||is.null(fit$alpha)||idx>nrow(fit$alpha))return(NA_character_)
  vars<-if(!is.null(fit$variable_names))fit$variable_names else colnames(fit$alpha)
  if(is.null(vars)||!length(vars))return(NA_character_)
  vars[which.max(fit$alpha[idx,])]
}
out<-list();comp<-list();cred<-list();audit<-list()
for(loc in unique(pairs$locus)){
  lp<-pairs[locus==loc];pre<-file.path(o$`ld-dir`,loc,loc);sf<-paste0(pre,".duroc.snplist");lf<-paste0(pre,".duroc.ld.gz")
  if(!file.exists(sf)||!file.exists(lf)){audit[[length(audit)+1]]<-data.table(locus=loc,status="missing_duroc_ld",detail=paste(sf,lf,sep=";"));next}
  ids<-fread(sf,header=FALSE)[[1]];ld<-as.matrix(fread(cmd=paste("zcat",shQuote(lf)),header=FALSE))
  if(length(ids)!=nrow(ld)||nrow(ld)!=ncol(ld))stop("Duroc LD dimension mismatch: ",loc)
  traits<-unique(c(lp$phen1,lp$phen2));dat<-setNames(lapply(traits,function(t)get_trait(t)[SNP%in%ids]),traits)
  common<-Reduce(intersect,c(list(ids),lapply(dat,function(x)x$SNP)))
  if(length(common)){
    al<-lapply(dat,function(x)x[match(common,SNP)]);ok<-Reduce(`&`,lapply(al,function(x)complete.cases(x[,.(BETA,SE,N,AF)])))
    common<-common[ok]
  }
  if(length(common)<100){audit[[length(audit)+1]]<-data.table(locus=loc,status="too_few_common_snps",n_snps=length(common));next}
  R<-ld[match(common,ids),match(common,ids),drop=FALSE];R<-.99*R+.01*diag(nrow(R));dimnames(R)<-list(common,common)
  dat<-lapply(dat,function(x)x[match(common,SNP)])
  fits<-list()
  for(t in traits){
    d<-dat[[t]];ds<-list(beta=d$BETA,varbeta=d$SE^2,snp=d$SNP,MAF=pmin(d$AF,1-d$AF),position=d$BP,
      N=round(median(d$N,na.rm=TRUE)),type="quant",LD=R)
    fits[[t]]<-tryCatch(runsusie(ds,maxit=1000,coverage=.95,L=min(10L,max(1L,floor(nrow(d)/100L)))),error=function(e)e)
    if(inherits(fits[[t]],"error"))audit[[length(audit)+1]]<-data.table(locus=loc,trait=t,status="susie_failed",detail=conditionMessage(fits[[t]]))
    else cred[[length(cred)+1]]<-extract_cs(fits[[t]],t,loc)
  }
  for(i in seq_len(nrow(lp))){
    x<-lp[i];f1<-fits[[x$phen1]];f2<-fits[[x$phen2]]
    if(inherits(f1,"error")||inherits(f2,"error")){audit[[length(audit)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,status="susie_failed");next}
    ans<-tryCatch(coloc.susie(f1,f2,p12=1e-5),error=function(e)e)
    if(inherits(ans,"error")||is.null(ans$summary)||!nrow(ans$summary)){
      audit[[length(audit)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,status="coloc_failed",detail=if(inherits(ans,"error"))conditionMessage(ans)else"empty_summary");next
    }
    raw<-ans$summary;sm<-as.data.table(raw);pair_names<-rownames(raw)
    if(is.null(pair_names)||length(pair_names)!=nrow(sm)||all(pair_names==as.character(seq_len(nrow(sm)))))pair_names<-sprintf("component_pair_%03d",seq_len(nrow(sm)))
    sm[,component_pair:=pair_names];h4c<-grep("PP.H4",names(sm),value=TRUE)[1];h3c<-grep("PP.H3",names(sm),value=TRUE)[1]
    h4<-as.numeric(sm[[h4c]]);h3<-as.numeric(sm[[h3c]]);h4[!is.finite(h4)]<-0;h3[!is.finite(h3)]<-0
    if(!"idx1"%in%names(sm))sm[,idx1:=NA_integer_];if(!"idx2"%in%names(sm))sm[,idx2:=NA_integer_]
    sm[,`:=`(locus=loc,phen1=x$phen1,phen2=x$phen2,component_index=.I,
      hit1=vapply(idx1,function(z)component_hit(f1,as.integer(z)),character(1)),
      hit2=vapply(idx2,function(z)component_hit(f2,as.integer(z)),character(1)),
      has_shared_component=h4>=o$h4,has_linked_component=h3>=o$h3&h4<o$h4,ld_shrinkage=.01)]
    setcolorder(sm,c("locus","phen1","phen2","component_index","component_pair","idx1","idx2","hit1","hit2"))
    comp[[length(comp)+1]]<-sm;b4<-which.max(h4);b3<-which.max(h3);shared<-any(h4>=o$h4);linked<-any(h3>=o$h3&h4<o$h4)
    cls<-if(shared&&linked)"mixed"else if(shared)"shared_only"else if(linked)"linked_only"else"unresolved"
    out[[length(out)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,n_snps=length(common),max_pp_h4_duroc=h4[b4],
      pp_h3_at_max_h4_duroc=h3[b4],region_max_component_pair=sm$component_pair[b4],region_max_idx1=sm$idx1[b4],region_max_idx2=sm$idx2[b4],
      region_max_hit1=sm$hit1[b4],region_max_hit2=sm$hit2[b4],max_pp_h3_duroc=h3[b3],pp_h4_at_max_h3_duroc=h4[b3],
      has_shared_duroc=shared,has_linked_duroc=linked,classification_duroc=cls,ld_shrinkage=.01)
    audit[[length(audit)+1]]<-data.table(locus=loc,phen1=x$phen1,phen2=x$phen2,status="completed",n_snps=length(common),n_component_pairs=nrow(sm))
  }
}
write_dt<-function(x,path,empty){z<-rbindlist(Filter(function(y)!is.null(y)&&nrow(y),x),fill=TRUE);if(!nrow(z))z<-empty;dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);fwrite(unique(z),path,sep="\t",na="NA")}
write_dt(out,o$out,data.table(locus=character(),phen1=character(),phen2=character()))
write_dt(comp,o$`component-out`,data.table(locus=character(),phen1=character(),phen2=character(),component_index=integer(),component_pair=character(),idx1=integer(),idx2=integer(),hit1=character(),hit2=character()))
write_dt(cred,o$`credible-out`,data.table(locus=character(),trait=character(),component=integer(),cs_name=character(),SNP=character(),pip=numeric(),cs_size=integer()))
write_dt(audit,o$`audit-out`,data.table(locus=character(),status=character(),detail=character()))
