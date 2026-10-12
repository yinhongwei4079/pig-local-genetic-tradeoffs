#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc);library(susieR);library(optparse)})
opts<-parse_args(OptionParser(option_list=list(
  make_option("--pairs",type="character"),make_option("--harmonized",type="character"),
  make_option("--ld-dir",type="character"),make_option("--out-dir",type="character"),
  make_option("--h4",type="double",default=.8),make_option("--h3",type="double",default=.8),
  make_option("--seed",type="integer",default=20260907))))
dir.create(opts$`out-dir`,recursive=TRUE,showWarnings=FALSE);set.seed(opts$seed)
pairs<-unique(fread(opts$pairs),by=c("locus","phen1","phen2"));traits<-unique(c(pairs$phen1,pairs$phen2))
sumstats<-setNames(lapply(traits,function(x)fread(cmd=paste("zcat",shQuote(file.path(opts$harmonized,paste0(x,".lava.tsv.gz")))))),traits)

fit_susie<-function(dat,R,lambda){
  R2<-(1-lambda)*R+lambda*diag(nrow(R));dimnames(R2)<-list(dat$SNP,dat$SNP)
  d<-list(beta=dat$BETA,varbeta=dat$SE^2,snp=dat$SNP,MAF=pmin(dat$AF,1-dat$AF),
          position=dat$BP,type="quant",N=round(median(dat$N,na.rm=TRUE)),LD=R2)
  coloc::runsusie(d,maxit=1000,coverage=.95,L=min(10L,max(1L,floor(nrow(dat)/100L))))
}
extract_cs<-function(fit,trait,locus,lambda){
  if(is.null(fit$sets$cs)||!length(fit$sets$cs))return(NULL)
  vars<-if(!is.null(fit$variable_names))fit$variable_names else names(fit$pip)
  rbindlist(lapply(seq_along(fit$sets$cs),function(i){idx<-fit$sets$cs[[i]];data.table(locus,trait,lambda,component=i,SNP=vars[idx],pip=as.numeric(fit$pip[idx]))}),fill=TRUE)
}
classify<-function(h3,h4){
  shared<-any(h4>=opts$h4,na.rm=TRUE);linked<-any(h3>=opts$h3&h4<opts$h4,na.rm=TRUE)
  list(shared=shared,linked=linked,label=if(shared&&linked)"mixed" else if(shared)"shared_only" else if(linked)"linked_only" else "unresolved")
}
get_lead<-function(co,best,d1,d2){
  joint<-merge(d1[,.(SNP,BETA1=BETA,P1=P)],d2[,.(SNP,BETA2=BETA,P2=P)],by="SNP")
  fallback<-joint[which.min(pmax(P1,1e-300)*pmax(P2,1e-300)),SNP][1]
  if(is.null(co$results)||!nrow(co$results))return(fallback)
  rr<-as.data.table(co$results);snpcol<-intersect(c("snp","SNP"),names(rr))[1]
  ppcols<-grep("^SNP\\.PP\\.H4",names(rr),value=TRUE)
  if(is.na(snpcol)||!length(ppcols))return(fallback)
  x<-suppressWarnings(as.numeric(rr[[ppcols[min(best,length(ppcols))]]]));if(!any(is.finite(x)))return(fallback)
  as.character(rr[[snpcol]][which.max(replace(x,!is.finite(x),-Inf))])
}

summaries<-components<-cs_rows<-shared_rows<-sensitivity<-audit<-list()
for(loc in unique(pairs$locus)){
  lp<-pairs[locus==loc];meta<-lp[1];sf<-file.path(opts$`ld-dir`,loc,paste0(loc,".snplist"));lf<-file.path(opts$`ld-dir`,loc,paste0(loc,".ld.gz"))
  if(!file.exists(sf)||!file.exists(lf)){audit[[length(audit)+1]]<-data.table(locus=loc,status="missing_ld",detail=paste(sf,lf,sep=";"));next}
  ids<-fread(sf,header=FALSE)[[1]];R<-as.matrix(fread(cmd=paste("zcat",shQuote(lf)),header=FALSE))
  if(length(ids)!=nrow(R)||nrow(R)!=ncol(R))stop("LD dimension mismatch: ",loc)
  lt<-unique(c(lp$phen1,lp$phen2));dat<-setNames(lapply(lt,function(t)copy(sumstats[[t]])[CHR==meta$chr&BP>=meta$start&BP<=meta$stop]),lt)
  common<-Reduce(intersect,c(list(ids),lapply(dat,function(x)x$SNP)))
  if(length(common)){al<-lapply(dat,function(x)x[match(common,SNP)]);ok<-Reduce(`&`,lapply(al,function(x)complete.cases(x[,.(BETA,SE,N,AF)])));common<-common[ok]}
  if(length(common)<100){audit[[length(audit)+1]]<-data.table(locus=loc,status="too_few_common_snps",detail=length(common));next}
  Rsub<-R[match(common,ids),match(common,ids),drop=FALSE];dat<-lapply(dat,function(x)x[match(common,SNP)])
  fits<-list()
  for(lambda in c(.01,.05)){
    lk<-as.character(lambda);fits[[lk]]<-list()
    for(t in lt){
      set.seed(opts$seed+match(loc,unique(pairs$locus))*100L+match(t,lt)*10L+round(lambda*100))
      f<-tryCatch(fit_susie(dat[[t]],Rsub,lambda),error=function(e)e)
      if(inherits(f,"error"))audit[[length(audit)+1]]<-data.table(locus=loc,trait=t,lambda,status="susie_failed",detail=conditionMessage(f))
      else{fits[[lk]][[t]]<-f;if(lambda==.01)cs_rows[[length(cs_rows)+1]]<-extract_cs(f,t,loc,lambda)}
    }
  }
  for(ii in seq_len(nrow(lp))){pr<-lp[ii]
    for(lambda in c(.01,.05))for(p12 in c(1e-5,5e-6)){
      f1<-fits[[as.character(lambda)]][[pr$phen1]];f2<-fits[[as.character(lambda)]][[pr$phen2]];if(is.null(f1)||is.null(f2))next
      co<-tryCatch(coloc.susie(f1,f2,p12=p12),error=function(e)e)
      if(inherits(co,"error")||is.null(co$summary)||!nrow(co$summary)){audit[[length(audit)+1]]<-data.table(locus=loc,phen1=pr$phen1,phen2=pr$phen2,lambda,p12,status="coloc_failed",detail=if(inherits(co,"error"))conditionMessage(co)else"empty_summary");next}
      summary_raw<-co$summary;sm<-as.data.table(summary_raw);pair_names<-rownames(summary_raw)
      if(is.null(pair_names)||length(pair_names)!=nrow(sm)||all(pair_names==as.character(seq_len(nrow(sm)))))pair_names<-sprintf("component_pair_%03d",seq_len(nrow(sm)))
      sm[,component_pair:=pair_names];setcolorder(sm,"component_pair");h4c<-grep("PP.H4",names(sm),value=TRUE)[1];h3c<-grep("PP.H3",names(sm),value=TRUE)[1]
      h4<-suppressWarnings(as.numeric(sm[[h4c]]));h3<-suppressWarnings(as.numeric(sm[[h3c]]));h4[!is.finite(h4)]<-0;h3[!is.finite(h3)]<-0
      b4<-which.max(h4);b3<-which.max(h3);cl<-classify(h3,h4)
      sm[,`:=`(locus=loc,phen1=pr$phen1,phen2=pr$phen2,lambda=lambda,p12=p12,component_index=.I,
               has_shared_component=h4>=opts$h4,has_linked_component=h3>=opts$h3&h4<opts$h4)]
      components[[length(components)+1]]<-sm
      sensitivity[[length(sensitivity)+1]]<-data.table(locus=loc,phen1=pr$phen1,phen2=pr$phen2,lambda,p12,n_snps=length(common),
        max_pp_h4=h4[b4],pp_h3_at_max_h4=h3[b4],best_shared_component_pair=sm$component_pair[b4],max_pp_h3=h3[b3],
        pp_h4_at_max_h3=h4[b3],best_linked_component_pair=sm$component_pair[b3],has_shared=cl$shared,has_linked=cl$linked,classification=cl$label)
      if(lambda==.01&&p12==1e-5){
        lead<-get_lead(co,b4,dat[[pr$phen1]],dat[[pr$phen2]]);b1<-dat[[pr$phen1]][SNP==lead,BETA][1];b2<-dat[[pr$phen2]][SNP==lead,BETA][1]
        direction<-if(!cl$shared)"not_applicable"else if(!is.finite(b1*b2))"unresolved"else if(b1*b2>0)"synergistic"else"antagonistic"
        summaries[[length(summaries)+1]]<-data.table(locus=loc,chr=meta$chr,start=meta$start,stop=meta$stop,phen1=pr$phen1,phen2=pr$phen2,n_snps=length(common),
          max_pp_h4=h4[b4],pp_h3_at_max_h4=h3[b4],shared_component_pair=sm$component_pair[b4],max_pp_h3=h3[b3],pp_h4_at_max_h3=h4[b3],
          linked_component_pair=sm$component_pair[b3],has_shared=cl$shared,has_linked=cl$linked,classification=cl$label,
          favourable_direction=direction,lead_shared_snp=lead,beta1_at_lead=b1,beta2_at_lead=b2)
        if(!is.null(co$results)&&nrow(co$results)){rr<-as.data.table(co$results);rr[,`:=`(locus=loc,phen1=pr$phen1,phen2=pr$phen2,lambda=lambda,p12=p12)];shared_rows[[length(shared_rows)+1]]<-rr}
      }
      audit[[length(audit)+1]]<-data.table(locus=loc,phen1=pr$phen1,phen2=pr$phen2,lambda,p12,status="completed",detail=paste0("n_snps=",length(common),";components=",nrow(sm)))
    }
  }
}
write_table<-function(x,name,empty){z<-rbindlist(Filter(function(y)!is.null(y)&&nrow(y),x),fill=TRUE);if(!nrow(z))z<-empty;fwrite(unique(z),file.path(opts$`out-dir`,name),sep="\t",na="NA")}
write_table(summaries,"coloc_summary.tsv",data.table(locus=character(),phen1=character(),phen2=character()))
write_table(components,"coloc_component_summary.tsv",data.table(locus=character(),phen1=character(),phen2=character(),component_pair=character()))
write_table(cs_rows,"credible_sets.tsv",data.table(locus=character(),trait=character(),lambda=numeric(),component=integer(),SNP=character(),pip=numeric()))
write_table(shared_rows,"shared_variant_posterior.tsv",data.table(locus=character(),phen1=character(),phen2=character()))
write_table(sensitivity,"coloc_sensitivity.tsv",data.table(locus=character(),phen1=character(),phen2=character(),lambda=numeric(),p12=numeric()))
write_table(audit,"coloc_attempt_audit.tsv",data.table(locus=character(),status=character(),detail=character()))
