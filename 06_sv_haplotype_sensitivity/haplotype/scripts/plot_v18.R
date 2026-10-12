#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
a=commandArgs(trailingOnly=TRUE); root=a[1];td=file.path(root,'results/tables');fd=file.path(root,'results/figures');dir.create(fd,recursive=TRUE,showWarnings=FALSE)
f=fread(file.path(td,'ST_V18_06_population_haplotype_frequencies.tsv'));f[,population:=factor(population,levels=c('Duroc','GVM_LargeWhite','GVM_all'))]
p1=ggplot(f,aes(haplotype,frequency,fill=population))+geom_col(position='dodge')+facet_wrap(~locus,ncol=2)+scale_y_continuous(labels=scales::percent)+labs(x='Two-anchor haplotype',y='Frequency',fill='Population',title='Prespecified haplotype portability across pig populations')+theme_bw(base_size=10)+theme(legend.position='top')
ggsave(file.path(fd,'Figure_V18_1_population_haplotype_frequencies.pdf'),p1,width=8,height=6)
e=fread(file.path(td,'ST_V18_03_Duroc_haplotype_effects.tsv'))[scale=='raw'];e[,lo:=beta-1.96*se];e[,hi:=beta+1.96*se];e[,label:=paste(locus,trait,haplotype,sep=' | ')]
p2=ggplot(e,aes(beta,reorder(label,beta)))+geom_vline(xintercept=0,lty=2,col='grey50')+geom_errorbarh(aes(xmin=lo,xmax=hi),height=.2)+geom_point(aes(colour=trait),size=2)+labs(x='Duroc raw-scale haplotype effect (95% CI)',y=NULL,colour='Trait',title='Prespecified Duroc haplotype effects')+theme_bw(base_size=9)
ggsave(file.path(fd,'Figure_V18_2_Duroc_haplotype_effects.pdf'),p2,width=8,height=7)
r=fread(file.path(td,'ST_V18_08_public_recombination_map.tsv'));r[,sex:=factor(sex,levels=c('male','female','sex_averaged'))]
p3=ggplot(r,aes(locus,expected_recombinant_gametes_per_1000,colour=sex,group=sex))+geom_point(size=2)+geom_line()+labs(x=NULL,y='Expected recombinant gametes per 1,000 (map-derived)',colour='Map',title='Historical recombination potential between anchor variants')+theme_bw(base_size=10)+theme(legend.position='top')
ggsave(file.path(fd,'Figure_SV18_1_public_recombination_potential.pdf'),p3,width=7,height=4.5)
i=fread(file.path(td,'ST_V18_12_integrated_evidence_and_claims.tsv'));long=melt(i,id.vars='locus',measure.vars=c('duroc_haplotype_both_traits_bonf','duroc_interaction_any_bonf','yorkshire_direction_concordant','yorkshire_both_trait_regional_bonf','largewhite_four_haplotypes'));long[,value:=as.integer(as.logical(value))]
p4=ggplot(long,aes(variable,locus,fill=factor(value)))+geom_tile(colour='white')+scale_fill_manual(values=c('0'='grey90','1'='#1B9E77'),labels=c('No','Yes'))+labs(x=NULL,y=NULL,fill='Criterion',title='Locked evidence criteria')+theme_bw(base_size=9)+theme(axis.text.x=element_text(angle=35,hjust=1))
ggsave(file.path(fd,'Figure_SV18_2_locked_evidence_matrix.pdf'),p4,width=8,height=4.5)
h=fread(file.path(td,'ST_V18_08b_NSR_hybrid_context_summary.tsv'));hl=melt(h,id.vars=c('locus','modal_hybrid_class'),measure.vars=c('mean_lambda_genomewide_percentile','mean_FST_genomewide_percentile','mean_window_event_percentile'),variable.name='metric',value.name='percentile')
p5=ggplot(hl,aes(locus,percentile,fill=metric))+geom_col(position='dodge')+geom_hline(yintercept=50,lty=2,colour='grey50')+labs(x=NULL,y='Genome-wide percentile',fill='LW–Min F2 metric',title='External 100-kb hybrid and recombination context')+theme_bw(base_size=9)+theme(legend.position='top')
ggsave(file.path(fd,'Figure_SV18_3_NSR_hybrid_context.pdf'),p5,width=8,height=4.5)
cat('V18_FIGURES_COMPLETE=',fd,'\n',sep='')
