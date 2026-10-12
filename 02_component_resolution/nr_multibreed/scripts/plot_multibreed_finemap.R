#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales)})
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=2)stop("Usage: plot_multibreed_finemap.R analysis_root out.pdf")
root<-args[1];out<-args[2];breeds<-c("Duroc","Landrace","Yorkshire","Pietrain")
x<-rbindlist(lapply(breeds,function(b){p<-fread(file.path(root,"work/susie",paste0(b,".variants.tsv")));q<-fread(file.path(root,"results/susie",paste0(b,".pip.tsv")));z<-merge(p,q,by="variant_ID");z[,breed:=b];z[,.(breed,variant_ID,BP,PIP)]}))
cs<-fread(file.path(root,"results/integration/ST_V20_02_credible_set_members.tsv"));cs[,in_cs:=TRUE];x<-merge(x,cs[,.(breed,variant_ID,cs,in_cs)],by=c("breed","variant_ID"),all.x=TRUE);x[is.na(in_cs),in_cs:=FALSE]
p<-ggplot(x,aes(BP/1e6,PIP))+geom_point(aes(colour=in_cs),size=.55,alpha=.7)+geom_vline(xintercept=97.570736,linetype=3)+geom_vline(xintercept=97.595573,linetype=2)+geom_vline(xintercept=97.600601,linetype=3)+facet_wrap(~breed,ncol=1)+scale_colour_manual(values=c(`FALSE`="grey75",`TRUE`="#C73E1D"))+labs(x="SSC7 position (Mb)",y="SuSiE PIP",colour="95% credible set",title="Cross-breed fine-mapping of CT-derived rib number at P1L0136")+theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),legend.position="bottom")
ggsave(out,p,width=8.2,height=9.5);cat(sprintf("MULTIBREED_FINEMAP_FIGURE=%s\n",normalizePath(out)))
