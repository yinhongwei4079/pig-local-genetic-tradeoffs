#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc)})
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=3)stop("Usage: run_coloc_nr_vs_primary.R <nr_input_dir> <part1_harmonized_dir> <out.tsv>")
nrdir<-normalizePath(args[1],mustWork=TRUE);pdir<-normalizePath(args[2],mustWork=TRUE);outfile<-args[3]
pick<-function(nms,choices,required=TRUE){hit<-choices[tolower(choices)%in%tolower(nms)];if(!length(hit)){if(required)stop("Missing one of columns: ",paste(choices,collapse=","));return(NA_character_)};nms[match(tolower(hit[1]),tolower(nms))]}
std_primary<-function(path){x<-fread(path);nms<-names(x);snp<-pick(nms,c("SNP","variant_ID","ID"));beta<-pick(nms,c("BETA","beta","b"));se<-pick(nms,c("SE","se"));a1<-pick(nms,c("A1","effect_allele","EA"));a2<-pick(nms,c("A2","other_allele","NEA"));maf<-pick(nms,c("MAF","maf","EAF","effect_allele_frequency","AF"),FALSE);nn<-pick(nms,c("N","sample_size","n"),FALSE);bp<-pick(nms,c("BP","POS","bp"),FALSE)
  y<-x[,.(snp=as.character(get(snp)),beta=as.numeric(get(beta)),se=as.numeric(get(se)),a1=toupper(get(a1)),a2=toupper(get(a2)))];y[,bp:=if(!is.na(bp))as.integer(x[[bp]])else as.integer(sub(".*?([0-9]+)[_:]([0-9]+).*","\\2",snp))];y[,maf:=if(!is.na(maf))pmin(as.numeric(x[[maf]]),1-as.numeric(x[[maf]]))else NA_real_];y[,n:=if(!is.na(nn))as.numeric(x[[nn]])else NA_real_];y}
align<-function(nr,tr){z<-merge(nr,tr,by="bp",suffixes=c("_nr","_tr"),allow.cartesian=FALSE);z<-z[(a1_nr==a1_tr&a2_nr==a2_tr)|(a1_nr==a2_tr&a2_nr==a1_tr)];z[,flip:=a1_nr==a2_tr&a2_nr==a1_tr];z[flip==TRUE,beta_tr:=-beta_tr];z}
res<-list();k<-0L
for(trait in c("BFT","LMD")){pp<-file.path(pdir,paste0(trait,".lava.tsv.gz"));if(!file.exists(pp))stop("Primary harmonized file missing: ",pp);tr<-std_primary(pp);if(all(is.na(tr$maf))||all(is.na(tr$n)))stop(trait,": primary summary lacks MAF/EAF or N; coloc gate is not met")
  for(breed in c("Duroc","Landrace","Yorkshire","Pietrain")){x<-fread(file.path(nrdir,paste0(breed,"_NR.tsv")));nr<-x[,.(bp=as.integer(BP),beta_nr=as.numeric(BETA),se_nr=as.numeric(SE),a1_nr=toupper(effect_allele),a2_nr=toupper(other_allele),maf_nr=pmin(effect_allele_frequency,1-effect_allele_frequency),n_nr=as.numeric(sample_size))];z<-align(nr,tr);z<-z[is.finite(beta_nr)&is.finite(se_nr)&is.finite(beta_tr)&is.finite(se_tr)&is.finite(maf_nr)&is.finite(maf_tr)&maf_nr>0&maf_tr>0];if(nrow(z)<100)next
    d1<-list(beta=z$beta_nr,varbeta=z$se_nr^2,MAF=z$maf_nr,N=median(z$n_nr),type="quant",snp=as.character(z$bp));d2<-list(beta=z$beta_tr,varbeta=z$se_tr^2,MAF=z$maf_tr,N=median(z$n_tr,na.rm=TRUE),type="quant",snp=as.character(z$bp))
    for(p12 in c(1e-6,1e-5,1e-4)){cc<-coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=p12);k<-k+1L;s<-cc$summary;res[[k]]<-data.table(breed,primary_trait=trait,p12,n_snps=nrow(z),PP.H0=unname(s["PP.H0.abf"]),PP.H1=unname(s["PP.H1.abf"]),PP.H2=unname(s["PP.H2.abf"]),PP.H3=unname(s["PP.H3.abf"]),PP.H4=unname(s["PP.H4.abf"]))}
  }
}
ans<-rbindlist(res,fill=TRUE);fwrite(ans,outfile,sep="\t");cat(sprintf("COLOC_COMPLETE=%s rows=%d\n",normalizePath(outfile),nrow(ans)))
