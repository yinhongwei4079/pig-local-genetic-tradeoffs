#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=2)stop('usage: plot_v20.R EVIDENCE_TSV OUT_PDF')
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
d<-fread(args[1])
to_bool<-function(v){z<-tolower(trimws(as.character(v)));fifelse(z%in%c('true','t','1','yes','y'),1,fifelse(z%in%c('false','f','0','no','n'),0,NA_real_))}
x<-rbindlist(list(
 data.table(locus=d$locus,variable='landrace_region_significant',score=to_bool(d$landrace_region_significant)),
 data.table(locus=d$locus,variable='pair_lead_r2',score=pmin(1,pmax(0,as.numeric(d$pair_lead_r2)))),
 data.table(locus=d$locus,variable='frozen_coordinate_direction_concordant',score=to_bool(d$frozen_coordinate_direction_concordant)),
 data.table(locus=d$locus,variable='max_cross_CS_r2',score=pmin(1,pmax(0,as.numeric(d$max_cross_CS_r2))))
),use.names=TRUE)
x[,variable:=factor(variable,levels=c('landrace_region_significant','pair_lead_r2','frozen_coordinate_direction_concordant','max_cross_CS_r2'))]
p<-ggplot(x,aes(variable,locus,fill=score))+geom_tile(color='white')+geom_text(aes(label=ifelse(is.na(score),'NA',sprintf('%.2f',score))),size=3)+scale_fill_gradient(low='#f3f4f6',high='#b2182b',limits=c(0,1),na.value='#bdbdbd')+labs(x=NULL,y=NULL,fill='Evidence',title='Landrace validation of frozen BFT loci')+theme_bw()+theme(axis.text.x=element_text(angle=30,hjust=1))
ggsave(args[2],p,width=8,height=4.5)
