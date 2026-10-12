#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales)})
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=2)stop("Usage: plot_nr_summary.R <input_dir> <output_dir>")
inp<-normalizePath(args[1],mustWork=TRUE);out<-args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
cohorts<-c("Duroc","Landrace","Yorkshire","Pietrain","META")
tabs<-rbindlist(lapply(cohorts,function(cohort){
  x<-fread(file.path(inp,paste0(cohort,"_NR.tsv")))
  setnames(x,c("P_value","BETA","SE"),c("P","beta","se"));x[,cohort:=cohort]
  x[,.(cohort,variant_ID,BP=as.numeric(BP),beta,se,P)]
}),fill=TRUE);tabs[,logp:=-log10(pmax(P,.Machine$double.xmin))]
p1<-ggplot(tabs,aes(BP/1e6,logp,colour=cohort))+geom_point(size=.35,alpha=.55)+
  geom_vline(xintercept=97.570736,linetype=3,colour="grey25")+
  geom_vline(xintercept=97.595573,linetype=2,colour="grey25")+
  geom_vline(xintercept=97.600601,linetype=3,colour="grey25")+
  facet_wrap(~cohort,ncol=1,scales="free_y")+scale_colour_brewer(palette="Dark2",guide="none")+
  labs(x="SSC7 position (Mb, Sscrofa11.1)",y=expression(-log[10](P)),title="Independent CT-derived number-of-ribs evidence at P1L0136")+
  theme_bw(base_size=10)+theme(panel.grid.minor=element_blank())
ggsave(file.path(out,"Figure_NR_regional_by_breed.pdf"),p1,width=8.2,height=10.5)
targets<-data.table(target=c("Primary BFT lead","Published LY NR/NTLV lead","Primary LMD lead"),BP=c(97600601,97595573,97570736))
forest<-merge(tabs[cohort!="META"],targets,by="BP",allow.cartesian=TRUE);forest[,`:=`(lo=beta-1.96*se,hi=beta+1.96*se,label=paste(target,cohort,sep=" | "))]
fwrite(forest,file.path(out,"forest_data_frozen_variants.tsv"),sep="\t")
p2<-ggplot(forest,aes(beta,label,colour=cohort))+geom_vline(xintercept=0,colour="grey60")+
  geom_errorbarh(aes(xmin=lo,xmax=hi),height=.15)+geom_point(size=2)+facet_wrap(~target,scales="free_y",ncol=1)+
  scale_colour_brewer(palette="Dark2")+labs(x="Effect on number of ribs (effect-allele scale)",y=NULL,title="Breed-specific effects at frozen P1L0136 coordinates")+
  theme_bw(base_size=10)+theme(legend.position="bottom")
ggsave(file.path(out,"Figure_NR_frozen_variant_forest.pdf"),p2,width=8.2,height=7.2)
cat(sprintf("NR_SUMMARY_FIGURES=%s\n",normalizePath(out)))
