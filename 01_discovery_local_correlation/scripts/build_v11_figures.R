#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(optparse)})
o<-parse_args(OptionParser(option_list=list(make_option("--hotfix-root",type="character"),make_option("--v11-root",type="character"))))
hf<-file.path(o$`hotfix-root`,"results");res<-file.path(o$`v11-root`,"results");td<-file.path(res,"tables")
main<-file.path(res,"figures/main");supp<-file.path(res,"figures/supplementary");dir.create(main,recursive=TRUE,showWarnings=FALSE);dir.create(supp,recursive=TRUE,showWarnings=FALSE)
theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),strip.background=element_rect(fill="#E8EEF4"),legend.position="right"))
save2<-function(p,path,w=8,h=5){ggsave(paste0(path,".pdf"),p,width=w,height=h,device=cairo_pdf);ggsave(paste0(path,".png"),p,width=w,height=h,dpi=320)}
t<-fread(file.path(td,"Table1_v11_core_evidence.tsv"));t[,pair:=paste(phen1,phen2,sep="–")];t[,label:=paste(locus,pair)]
l<-fread(file.path(td,"ST_V11_01_LAVA_window_sensitivity.tsv"));l[,label:=paste(candidate_locus,paste(phen1,phen2,sep="–"))];l[,window:=factor(window_bp/1e6,levels=c(.5,1,2),labels=c("0.5 Mb","1 Mb","2 Mb"))]
p1<-ggplot(l[status=="estimated"],aes(window,rho,group=label,color=label))+geom_hline(yintercept=0,color="grey65")+geom_errorbar(aes(ymin=rho_lower,ymax=rho_upper),width=.10)+geom_point(size=2.4)+geom_line()+labs(x="Fixed LAVA window",y="Local genetic correlation",color="Candidate",title="Local-correlation stability across window definitions")
save2(p1,file.path(main,"Figure1_LAVA_window_sensitivity"),8.4,5.4)

al<-fread(file.path(td,"ST_V11_03_component_alignment.tsv"));al[,label:=paste(locus,paste(phen1,phen2,sep="–"))]
al[,max_distance_mb:=aligned_max_distance_bp/1e6]
p2<-ggplot(al,aes(max_distance_mb,label,color=cross_ld_status,size=aligned_duroc_pp_h4))+geom_vline(xintercept=c(.25,1),linetype=c(3,2),color="grey55")+geom_point(alpha=.9)+scale_size_continuous(range=c(3,7),limits=c(0,1))+labs(x="Maximum lead-SNP distance between matched components (Mb)",y=NULL,color="Component alignment",size="Duroc H4",title="Component-resolved cross-LD alignment")
save2(p2,file.path(main,"Figure2_component_alignment"),9,5.2)

ev<-rbindlist(list(t[,.(label,evidence="Primary H4",value=primary_region_max_h4)],t[,.(label,evidence="Duroc aligned H4",value=duroc_aligned_h4)],t[,.(label,evidence="Three-window LAVA",value=as.numeric(lava_window_result=="3-window direction stable"))],t[,.(label,evidence="QTL mechanism",value=pmin(qtl_mechanism_n/10,1))],t[,.(label,evidence="PigBiobank exact",value=pmin(pigbiobank_exact_sig_n,1))]),fill=TRUE)
p3<-ggplot(ev,aes(evidence,label,fill=value))+geom_tile(color="white",size=.8)+geom_text(aes(label=ifelse(is.na(value),"NA",sprintf("%.2f",value))),size=3)+scale_fill_gradient(low="#F2F2F2",high="#0B6E75",limits=c(0,1),na.value="white")+labs(x=NULL,y=NULL,fill="Scaled evidence",title="Orthogonal evidence matrix")+theme(axis.text.x=element_text(angle=25,hjust=1))
save2(p3,file.path(main,"Figure3_evidence_matrix"),8.5,5.4)

q<-fread(file.path(td,"ST_V11_05_QTL22_mechanism_ledger.tsv"));q[,target:=paste0(gene_name," | ",trait," | ",qtl_type)];q[,mechanism_evidence:=factor(mechanism_evidence,levels=c("screen_only","moderate","high"))]
p4<-ggplot(q,aes(tissue,target,color=mechanism_evidence,size=pp_h4))+geom_point(alpha=.85)+facet_grid(locus~.,scales="free_y",space="free_y")+scale_color_manual(values=c(screen_only="#9E9E9E",moderate="#E69F00",high="#0072B2"),drop=FALSE)+scale_size_continuous(range=c(2,7),limits=c(0,1))+labs(x="PigGTEx tissue",y=NULL,color="Mechanistic evidence",size="QTL coloc H4",title="Twenty-two pre-specified QTL mechanism screens")+theme(axis.text.x=element_text(angle=30,hjust=1))
save2(p4,file.path(main,"Figure4_QTL22_mechanisms"),10,10)

p5<-ggplot(t,aes(local_rho,primary_region_max_h4,color=cross_ld_status,size=qtl_mechanism_n,label=locus))+geom_vline(xintercept=0,color="grey65")+geom_point(alpha=.9)+geom_text(vjust=-1,hjust=.5,show.legend=FALSE)+scale_size_continuous(range=c(3,10))+coord_cartesian(ylim=c(min(t$primary_region_max_h4,na.rm=TRUE)-.03,1.01))+labs(x="Local genetic correlation (1 Mb)",y="Primary-reference maximum H4",color="Cross-LD component status",size="QTL screens",title="Integrated evidence for the five core candidates")
save2(p5,file.path(main,"Figure5_integrated_candidate_map"),9,5.8)

s<-fread(file.path(td,"ST_V11_10_primary_parameter_sensitivity.tsv"));s[,setting:=paste0("lambda=",lambda,"; p12=",format(p12,scientific=TRUE))];s[,label:=paste(locus,paste(phen1,phen2,sep="–"))]
ps1<-ggplot(s,aes(setting,max_pp_h4,group=label,color=label))+geom_hline(yintercept=.8,linetype=2)+geom_point()+geom_line()+labs(x=NULL,y="Maximum H4",color="Candidate",title="Primary-reference parameter sensitivity")+theme(axis.text.x=element_text(angle=25,hjust=1));save2(ps1,file.path(supp,"FigureS1_parameter_sensitivity"),9,5.5)
cmp<-melt(al[,.(label,region_max=duroc_region_max_h4,component_aligned=aligned_duroc_pp_h4)],id.vars="label",variable.name="estimate",value.name="h4")
ps2<-ggplot(cmp,aes(estimate,h4,group=label,color=label))+geom_point()+geom_line()+geom_hline(yintercept=.8,linetype=2)+labs(x=NULL,y="Duroc H4",color="Candidate",title="Region maximum versus component-aligned Duroc evidence");save2(ps2,file.path(supp,"FigureS2_Duroc_region_vs_aligned"),8,5.4)
cs<-rbindlist(list(fread(file.path(td,"ST_V11_09_primary_credible_sets.tsv"))[,reference:="Primary"],fread(file.path(td,"ST_V11_08_Duroc_credible_sets.tsv"))[,reference:="Duroc"]),fill=TRUE);css<-cs[,.(cs_size=uniqueN(SNP)),by=.(reference,locus,trait,component)]
ps3<-ggplot(css,aes(reference,cs_size,color=locus))+geom_boxplot(outlier.shape=NA)+geom_jitter(width=.12,height=0)+scale_y_log10()+labs(x=NULL,y="95% credible-set size (log10)",color="Candidate",title="Credible-set sizes by LD reference");save2(ps3,file.path(supp,"FigureS3_credible_set_sizes"),7.5,5.2)
pb<-fread(file.path(td,"ST_V11_07_PigBiobank_candidate_pair_only.tsv"));pb[,sig:=-log10(pmax(regional_bh_q,1e-300))]
ps4<-ggplot(pb,aes(primary_trait,sig,color=mapping_relation,shape=distance_clump_lead))+geom_hline(yintercept=-log10(.05),linetype=2)+geom_point(size=3)+facet_wrap(~locus,scales="free_x")+labs(x="Candidate trait",y="-log10(regional BH q)",color="Trait mapping",shape="Near clump lead",title="PigBiobank recurrence restricted to candidate traits");save2(ps4,file.path(supp,"FigureS4_PigBiobank_pair_filtered"),9,5.5)
cp<-fread(file.path(res,"component_alignment/duroc_components.tsv"));h4c<-grep("PP.H4",names(cp),value=TRUE)[1];h3c<-grep("PP.H3",names(cp),value=TRUE)[1];cp[,plot_h3:=as.numeric(get(h3c))];cp[,plot_h4:=as.numeric(get(h4c))]
ps5<-ggplot(cp,aes(plot_h3,plot_h4,color=locus))+geom_vline(xintercept=.8,linetype=3)+geom_hline(yintercept=.8,linetype=3)+geom_point(alpha=.65)+labs(x="PP.H3",y="PP.H4",color="Candidate",title="All Duroc SuSiE component-pair comparisons");save2(ps5,file.path(supp,"FigureS5_all_Duroc_components"),7.2,5.5)
ps6<-ggplot(l,aes(window,rho,fill=status))+geom_hline(yintercept=0,color="grey65")+geom_col(position="dodge")+facet_wrap(~candidate_locus)+labs(x="Window",y="Local genetic correlation",fill="Estimation",title="LAVA window-estimation audit");save2(ps6,file.path(supp,"FigureS6_LAVA_window_audit"),9,5.5)
cat("V11_FIGURES_COMPLETE\n")
