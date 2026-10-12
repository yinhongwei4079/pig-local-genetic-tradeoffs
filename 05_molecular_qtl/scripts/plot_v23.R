#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales)})
a<-commandArgs(trailingOnly=TRUE);res<-a[1];tab<-file.path(res,"tables");main<-file.path(res,"figures/main");supp<-file.path(res,"figures/supplementary");dir.create(main,recursive=TRUE,showWarnings=FALSE);dir.create(supp,recursive=TRUE,showWarnings=FALSE)
read0<-function(p)tryCatch(fread(p),error=function(e)data.table())
eq<-read0(file.path(tab,"ST_V23_03_full_eQTL_coloc.tsv"));sq<-read0(file.path(tab,"ST_V23_04_full_sQTL_coloc.tsv"));x<-rbindlist(list(eq,sq),fill=TRUE)
if(nrow(x))x<-x[p12==1e-5 & is.finite(PP.H4)]
theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),strip.background=element_rect(fill="#F2F2F2")))
if(nrow(x)){
 x[,label:=ifelse(gene_symbol!="" & !is.na(gene_symbol),gene_symbol,phenotype_id)]
 top<-head(x[order(candidate_class,-PP.H4)][,.SD[1],by=.(locus,trait,qtl_type,tissue,label)][order(-PP.H4)],40)
 top[,mechanism:=factor(paste(label,tissue,qtl_type,sep=" | "),levels=rev(unique(paste(label,tissue,qtl_type,sep=" | "))))]
 p1<-ggplot(top,aes(trait,mechanism,fill=PP.H4))+geom_tile(color="white")+geom_text(aes(label=sprintf("%.2f",PP.H4)),size=2.7)+facet_grid(locus~.,scales="free_y",space="free_y")+scale_fill_gradientn(colors=c("#F3F4F6","#F2B134","#B42318"),limits=c(0,1),oob=squish)+labs(x=NULL,y=NULL,fill="PP.H4",title="Full-summary PigGTEx molecular-QTL colocalisation")
 ggsave(file.path(main,"Figure_V23_1_full_molQTL_heatmap.pdf"),p1,width=9,height=max(6,.24*nrow(top)+2));ggsave(file.path(main,"Figure_V23_1_full_molQTL_heatmap.png"),p1,width=9,height=max(6,.24*nrow(top)+2),dpi=300)
 p2<-ggplot(x,aes(PP.H3,PP.H4,color=candidate_class,shape=qtl_type))+geom_point(alpha=.75,size=2)+geom_hline(yintercept=.8,linetype=2,color="#B42318")+geom_abline(slope=1,intercept=0,linetype=3)+facet_wrap(~locus)+scale_color_manual(values=c(PREREGISTERED="#006D77",REGIONAL_DISCOVERY="#8D99AE"))+coord_equal(xlim=c(0,1),ylim=c(0,1))+labs(x="PP.H3: distinct linked signals",y="PP.H4: shared signal",color=NULL,shape=NULL,title="Shared versus distinct molecular components")
 ggsave(file.path(main,"Figure_V23_2_H3_H4_components.pdf"),p2,width=9,height=6);ggsave(file.path(main,"Figure_V23_2_H3_H4_components.png"),p2,width=9,height=6,dpi=300)
 p13<-head(x[locus=="P1L0136"][order(-PP.H4)],30)
 if(nrow(p13)){
  p13[,mechanism:=factor(paste(gene_symbol,tissue,qtl_type,trait,sep=" | "),levels=rev(unique(paste(gene_symbol,tissue,qtl_type,trait,sep=" | "))))]
  p3<-ggplot(p13,aes(PP.H4,mechanism,color=qtl_type,shape=candidate_class))+geom_segment(aes(x=pmin(PP.H3,PP.H4),xend=pmax(PP.H3,PP.H4),y=mechanism,yend=mechanism),alpha=.35)+geom_point(size=3)+geom_vline(xintercept=.8,linetype=2)+scale_x_continuous(limits=c(0,1))+labs(x="PP.H4 (line segment spans PP.H3 to PP.H4)",y=NULL,color=NULL,shape=NULL,title="P1L0136 full-summary regulatory mechanisms")
  ggsave(file.path(main,"Figure_V23_3_P1L0136_mechanisms.pdf"),p3,width=9,height=max(5,.25*nrow(p13)+1.5));ggsave(file.path(main,"Figure_V23_3_P1L0136_mechanisms.png"),p3,width=9,height=max(5,.25*nrow(p13)+1.5),dpi=300)
 }
}
if(nrow(rbindlist(list(eq,sq),fill=TRUE))){
 y<-rbindlist(list(eq,sq),fill=TRUE)[candidate_class=="PREREGISTERED" & is.finite(PP.H4)]
 if(nrow(y)){
  y[,prior:=factor(format(p12,scientific=TRUE),levels=c("1e-06","1e-05","1e-04"))]
  y[,mechanism:=paste(locus,gene_symbol,tissue,trait,qtl_type,sep=" | ")]
  ps<-ggplot(y,aes(prior,PP.H4,group=mechanism,color=locus))+geom_line()+geom_point()+geom_hline(yintercept=.8,linetype=2)+facet_wrap(~mechanism,scales="free_x")+scale_y_continuous(limits=c(0,1))+labs(x="p12 prior",y="PP.H4",color="Locus",title="Preregistered molecular mechanisms: prior sensitivity")
  ggsave(file.path(supp,"Figure_V23_S1_prior_sensitivity.pdf"),ps,width=12,height=max(6,2*ceiling(length(unique(y$mechanism))/3)))
 }
}
cat("V23_FIGURES_COMPLETE=",main,"\n",sep="")

