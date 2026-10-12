#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales); library(optparse)
})
opts <- parse_args(OptionParser(option_list=list(
  make_option("--analysis-root", type="character"),
  make_option("--manifest", type="character")
)))
root <- opts$`analysis-root`; res <- file.path(root,"results")
main_dir <- file.path(res,"figures/main"); supp_dir <- file.path(res,"figures/supplementary")
tab_dir <- file.path(res,"tables")
dir.create(main_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(supp_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(tab_dir, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_bw(base_size=10) + theme(panel.grid.minor=element_blank(), strip.background=element_rect(fill="grey92")))
save_plot <- function(p, stem, dir=main_dir, w=9, h=6) {
  ggsave(file.path(dir,paste0(stem,".pdf")), p, width=w, height=h, device=cairo_pdf)
  ggsave(file.path(dir,paste0(stem,".png")), p, width=w, height=h, dpi=320)
}
read0 <- function(path) if (file.exists(path) && file.info(path)$size>0) fread(path) else data.table()

qc <- fread(file.path(res,"qc/harmonization_qc.tsv"))
qc_long <- melt(qc, id.vars="trait", measure.vars=c("raw_variants","valid_nonambiguous","matched_reference"),
                variable.name="stage", value.name="variants")
p1 <- ggplot(qc_long, aes(trait, variants/1e6, fill=stage)) + geom_col(position="dodge") +
  labs(x=NULL,y="Variants (millions)",fill="QC stage",title="Input retention after allele harmonisation") +
  scale_fill_brewer(palette="Blues")
save_plot(p1,"Figure1_data_QC",w=9,h=5)

rg <- fread(file.path(res,"global/global_rg.tsv"))
if (nrow(rg)) {
  rg_plot <- copy(rg)
  if ("rg_interpretable" %in% names(rg_plot))
    rg_plot[is.na(rg_interpretable) | !rg_interpretable, `:=`(rg=NA_real_,se=NA_real_,p=NA_real_)]
  rg2 <- rbind(rg_plot[,.(phen1,phen2,rg,se,p)], rg_plot[,.(phen1=phen2,phen2=phen1,rg,se,p)])
  tr <- unique(c(rg2$phen1,rg2$phen2)); diag <- data.table(phen1=tr,phen2=tr,rg=1,se=0,p=0)
  rg2 <- unique(rbind(rg2,diag),by=c("phen1","phen2"))
  p2 <- ggplot(rg2,aes(phen1,phen2,fill=rg)) + geom_tile(color="white") +
    geom_text(aes(label=sprintf("%.2f",rg)),size=3) +
    scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-1,1)) +
    coord_equal() + labs(x=NULL,y=NULL,fill=expression(r[g]),title="Global genetic correlation") +
    theme(axis.text.x=element_text(angle=45,hjust=1))
  save_plot(p2,"Figure2_global_genetic_correlation",w=7,h=6)
}

lava <- fread(file.path(res,"local/lava_1000000.bivar.tsv"))
if (nrow(lava)) {
  chrmax <- lava[,.(len=as.numeric(max(stop))),by=chr][order(chr)]
  chrmax[,offset:=shift(cumsum(as.numeric(len)),fill=0)]
  lava <- merge(lava,chrmax[,.(chr,offset)],by="chr")
  lava[,mid:=(as.numeric(start)+as.numeric(stop))/2+offset]; lava[,sig:=q<=0.05]
  ticks <- chrmax[,.(chr,mid=offset+len/2)]
  p3 <- ggplot(lava,aes(mid,rho,color=rho,alpha=sig)) + geom_point(size=1.2) +
    geom_hline(yintercept=0,color="grey50") +
    scale_color_gradient2(low="#2166AC",mid="grey85",high="#B2182B",limits=c(-1,1)) +
    scale_alpha_manual(values=c(`TRUE`=1,`FALSE`=.22),guide="none") +
    scale_x_continuous(breaks=ticks$mid,labels=ticks$chr,expand=c(.005,.005)) +
    facet_grid(phen1~phen2,scales="free_y") + labs(x="Chromosome",y="Local genetic correlation",color=expression(r[g])) +
    theme(panel.spacing=unit(1.5,"mm"),axis.text.x=element_text(size=7))
  save_plot(p3,"Figure3_local_tradeoff_map",w=12,h=9)
}

co <- read0(file.path(res,"coloc/coloc_summary.tsv"))
duroc <- read0(file.path(res,"coloc/duroc_ld_sensitivity.tsv"))
if (nrow(co)) {
  co[,label:=paste0(locus,"\n",phen1,"/",phen2)]
  p4 <- ggplot(co,aes(pp_h3,pp_h4,color=favourable_direction,shape=classification)) +
    geom_vline(xintercept=.8,linetype=2,color="grey60") + geom_hline(yintercept=.8,linetype=2,color="grey60") +
    geom_point(size=3) + geom_text(aes(label=ifelse(pp_h4>=.8|pp_h3>=.8,label,"")),size=2.5,check_overlap=TRUE,vjust=-.6) +
    scale_color_manual(values=c(synergistic="#1B9E77",antagonistic="#D95F02",not_applicable="grey55")) +
    labs(x="Posterior for distinct linked signals (H3)",y="Posterior for shared signal (H4)",
         color="Favourable direction",shape="Classification",title="Shared versus separable signals")
  save_plot(p4,"Figure4_finemap_colocalisation",w=8,h=6)
}

qtl <- read0(file.path(res,"regulatory/qtl_coloc_screen.tsv"))
pip <- read0(file.path(res,"regulatory/piggtex_finemap_overlap.tsv"))
if (nrow(qtl)) {
  qt <- qtl[,.(max_pp_h4=max(pp_h4,na.rm=TRUE),n_targets=.N),by=.(locus,trait,tissue,qtl_type)]
  p5 <- ggplot(qt,aes(tissue,paste(locus,trait,sep=" / "),fill=max_pp_h4)) + geom_tile(color="white") +
    facet_wrap(~qtl_type,scales="free_y") + scale_fill_gradient(low="white",high="#762A83",limits=c(0,1)) +
    labs(x=NULL,y=NULL,fill="QTL PP.H4",title="Tissue and molecular-QTL support") +
    theme(axis.text.x=element_text(angle=45,hjust=1))
  save_plot(p5,"Figure5_regulatory_mechanisms",w=9,h=max(5,.24*nrow(unique(qt[,.(locus,trait)]))))
}

if (nrow(co)) {
  qcount <- if(nrow(qtl)) qtl[pp_h4>=.8,.(qtl_support=.N),by=locus] else data.table(locus=character(),qtl_support=integer())
  rank <- merge(co,qcount,by="locus",all.x=TRUE); rank[is.na(qtl_support),qtl_support:=0]
  if(nrow(duroc)) rank <- merge(rank,duroc[,.(locus,phen1,phen2,pp_h4_duroc,pp_h3_duroc,classification_duroc)],
                                by=c("locus","phen1","phen2"),all.x=TRUE)
  if(!"pp_h4_duroc"%in%names(rank)) rank[,pp_h4_duroc:=NA_real_]
  rank[,ld_stable:=!is.na(pp_h4_duroc) & classification=="shared" & pp_h4_duroc>=.8]
  rank[,evidence_score:=pp_h4 + pmin(qtl_support,5)/10 + .5*ld_stable]
  rank[,action:=fcase(classification=="shared" & !ld_stable,"LD-sensitive",
                      classification=="linked","Recombination target",
                      favourable_direction=="synergistic","Prioritise",
                      favourable_direction=="antagonistic","Balance index",
                      default="Unresolved")]
  p6 <- ggplot(rank,aes(pp_h4,evidence_score,color=action,size=qtl_support+1)) + geom_point(alpha=.85) +
    geom_text(aes(label=locus),size=2.6,check_overlap=TRUE,vjust=-.6) +
    scale_color_manual(values=c("Prioritise"="#1B9E77","Balance index"="#D95F02",
                                "Recombination target"="#7570B3","LD-sensitive"="#E6AB02","Unresolved"="grey55")) +
    labs(x="Shared-signal posterior",y="Evidence score",color="Breeding interpretation",size="QTL support + 1",
         title="Evidence-ranked breeding interpretation")
  save_plot(p6,"Figure6_breeding_action_map",w=8,h=6)
  fwrite(rank[order(-evidence_score)],file.path(tab_dir,"Table1_prioritised_loci.tsv"),sep="\t")
}

# Supplementary figures
save_plot(ggplot(qc,aes(trait,match_fraction,fill=status))+geom_col()+coord_flip()+
            geom_hline(yintercept=.5,linetype=2)+scale_y_continuous(labels=percent)+
            labs(x=NULL,y="Fraction matched",title="Reference matching rate"),
          "FigureS1_reference_matching",supp_dir,7,5)

man <- read0(file.path(res,"plot_data/manhattan_points.tsv.gz"))
if (nrow(man)) {
  cm <- man[,.(len=as.numeric(max(BP))),by=CHR][order(CHR)]
  cm[,offset:=shift(cumsum(as.numeric(len)),fill=0)]
  man <- merge(man,cm[,.(CHR,offset)],by="CHR"); man[,pos:=as.numeric(BP)+offset]
  tick <- cm[,.(CHR,pos=offset+len/2)]
  ps <- ggplot(man,aes(pos,-log10(pmax(P,1e-300)),color=factor(CHR%%2)))+geom_point(size=.35,alpha=.55)+
    geom_hline(yintercept=-log10(5e-8),linetype=2,color="#B2182B")+
    scale_x_continuous(breaks=tick$pos,labels=tick$CHR)+scale_color_manual(values=c("grey35","#2166AC"),guide="none")+
    facet_wrap(~trait,ncol=2,scales="free_y")+labs(x="Chromosome",y=expression(-log[10](P)))
  save_plot(ps,"FigureS2_trait_manhattan",supp_dir,11,12)
}

lava_sens <- rbindlist(lapply(c(500000,1000000,2000000),function(w){
  x<-read0(file.path(res,sprintf("local/lava_%s.bivar.tsv",w))); if(nrow(x))x[,window:=paste0(w/1e6," Mb")];x
}),fill=TRUE)
if(nrow(lava_sens)) save_plot(ggplot(lava_sens,aes(window,rho,fill=window))+geom_violin()+geom_boxplot(width=.15,outlier.shape=NA)+
  labs(x="Window",y="Local genetic correlation"),"FigureS3_LAVA_window_sensitivity",supp_dir,7,5)

cs <- read0(file.path(res,"coloc/credible_sets.tsv"))
if(nrow(cs)) save_plot(ggplot(cs[,.(size=uniqueN(SNP)),by=.(locus,trait,component)],aes(size,fill=trait))+geom_histogram(bins=30)+
  facet_wrap(~trait,scales="free_y")+labs(x="95% credible-set size",y="Count"),"FigureS4_credible_set_sizes",supp_dir,9,6)

sens <- read0(file.path(res,"coloc/coloc_sensitivity.tsv"))
if(nrow(sens)) save_plot(ggplot(sens,aes(factor(p12),pp_h4,color=factor(lambda),group=interaction(locus,phen1,phen2,lambda)))+
  geom_line(alpha=.4)+geom_point()+labs(x="Shared prior p12",y="PP.H4",color="LD shrinkage"),
  "FigureS5_coloc_prior_LD_sensitivity",supp_dir,8,6)

rep <- read0(file.path(res,"replication/pigbiobank_locus_replication.tsv"))
if(nrow(rep)) save_plot(ggplot(rep,aes(trait,locus,fill=-log10(pmax(min_p,1e-300))))+geom_tile()+
  scale_fill_gradient(low="white",high="#B2182B")+theme(axis.text.x=element_text(angle=60,hjust=1))+
  labs(x=NULL,y=NULL,fill=expression(-log[10](P))),"FigureS6_PigBiobank_locus_replication",supp_dir,12,7)

f2 <- read0(file.path(res,"replication/f2_credible_set_support.tsv"))
if(nrow(f2)) save_plot(ggplot(f2,aes(qtl_type,slope,color=qtl_type))+geom_jitter(width=.1)+geom_hline(yintercept=0)+
  labs(x=NULL,y="F2 QTL slope"),"FigureS7_F2_direction_support",supp_dir,6,5)

if(nrow(qtl)) save_plot(ggplot(qtl,aes(pp_h4,fill=tissue))+geom_histogram(bins=30)+facet_wrap(~qtl_type)+
  labs(x="Screening PP.H4",y="QTL targets"),"FigureS8_QTL_coloc_screen",supp_dir,8,5)

if(nrow(duroc) && nrow(co)) {
  dp <- merge(co[,.(locus,phen1,phen2,pp_h4)],duroc[,.(locus,phen1,phen2,pp_h4_duroc)],
              by=c("locus","phen1","phen2"))
  if(nrow(dp)) save_plot(ggplot(dp,aes(pp_h4,pp_h4_duroc))+geom_abline(slope=1,intercept=0,linetype=2,color="grey55")+
    geom_hline(yintercept=.8,linetype=3)+geom_vline(xintercept=.8,linetype=3)+geom_point()+
    geom_text(aes(label=locus),size=2.5,check_overlap=TRUE,vjust=-.6)+coord_equal(xlim=c(0,1),ylim=c(0,1))+
    labs(x="PP.H4 using PigGTEx LD",y="PP.H4 using Duroc LD",title="Independent LD-panel sensitivity"),
    "FigureS9_Duroc_LD_sensitivity",supp_dir,7,6)
}

# Tables and workbook
tables <- list(
  ST1_Data_QC=qc,
  ST2_Global_rg=rg,
  ST3_Local_LAVA=lava,
  ST4_Coloc=co,
  ST5_Credible_sets=cs,
  ST6_QTL_coloc=qtl,
  ST7_PigGTEx_PIP_overlap=pip,
  ST8_PigBiobank_replication=rep,
  ST9_F2_support=f2,
  ST10_Coloc_sensitivity=sens,
  ST11_Duroc_LD_sensitivity=duroc,
  ST12_Duroc_LD_audit=read0(file.path(root,"work/duroc_locus_ld/duroc_ld_audit.tsv")),
  ST13_Heritability_QC=read0(file.path(res,"global/heritability_qc.tsv"))
)
tables <- lapply(tables,function(x) if(ncol(x)==0)data.table(note="No qualifying records") else x)
for(nm in names(tables)) fwrite(tables[[nm]],file.path(tab_dir,paste0(nm,".tsv")),sep="\t")
