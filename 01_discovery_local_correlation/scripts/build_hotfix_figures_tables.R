#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(optparse)})
o<-parse_args(OptionParser(option_list=list(make_option("--base-root",type="character"),make_option("--hotfix-root",type="character"),make_option("--core",type="character"))))
base<-o$`base-root`;hot<-o$`hotfix-root`;res<-file.path(hot,"results");dir.create(file.path(res,"figures/main"),recursive=TRUE,showWarnings=FALSE);dir.create(file.path(res,"figures/supplementary"),recursive=TRUE,showWarnings=FALSE);dir.create(file.path(res,"tables"),recursive=TRUE,showWarnings=FALSE)
read0<-function(p){
  if(!file.exists(p)||is.na(file.info(p)$size)||file.info(p)$size==0)return(data.table())
  first<-readLines(p,n=1,warn=FALSE)
  if(!length(first)||!nzchar(trimws(first)))return(data.table())
  tryCatch(fread(p),error=function(e){warning("Treating unreadable optional table as empty: ",p," [",conditionMessage(e),"]");data.table()})
};core<-fread(o$core);co<-read0(file.path(res,"coloc/coloc_summary.tsv"));cmp<-read0(file.path(res,"coloc/coloc_component_summary.tsv"));sens<-read0(file.path(res,"coloc/coloc_sensitivity.tsv"));du<-read0(file.path(res,"coloc/duroc_ld_sensitivity.tsv"));qtl<-read0(file.path(res,"regulatory/qtl_coloc_screen.tsv"));rep<-read0(file.path(res,"replication/pigbiobank_locus_replication.tsv"));f2<-read0(file.path(res,"replication/f2_credible_set_support.tsv"));cs<-read0(file.path(res,"coloc/credible_sets.tsv"))
if(nrow(cmp)&&!"component_pair"%in%names(cmp))cmp[,component_pair:=sprintf("component_pair_%03d",if("component_index"%in%names(cmp))component_index else .I)]
if(!ncol(f2))f2<-data.table(locus=character(),trait=character(),component=integer(),SNP=character(),pip=numeric(),variant_norm=character(),phenotype_id=character(),variant_id=character(),qtl_type=character(),direction_evaluable=logical(),direction_note=character())
theme_set(theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold")))
savep<-function(p,n,w=8,h=5,supp=FALSE){d<-file.path(res,"figures",if(supp)"supplementary"else"main");ggsave(file.path(d,paste0(n,".pdf")),p,width=w,height=h,device=cairo_pdf);ggsave(file.path(d,paste0(n,".png")),p,width=w,height=h,dpi=320)}
pairkey<-function(a,b)ifelse(a<b,paste(a,b,sep="|"),paste(b,a,sep="|"));core[,pair:=pairkey(phen1,phen2)]

# Match each prespecified region to its strongest overlapping 1-Mb LAVA test for the same unordered pair.
lava<-read0(file.path(base,"results/local/lava_1000000.bivar.tsv"));local<-list()
for(i in seq_len(nrow(core))){x<-core[i];z<-lava[chr==x$chr&pairkey(phen1,phen2)==x$pair&start<=x$stop&stop>=x$start]
  if(nrow(z)){z[,overlap:=pmax(0,pmin(stop,x$stop)-pmax(start,x$start)+1)];z<-z[order(q,-overlap)][1];local[[i]]<-data.table(locus=x$locus,local_lava_locus=z$locus,local_rho=z$rho,local_rho_lower=z$rho.lower,local_rho_upper=z$rho.upper,local_p=z$p,local_q=z$q)}}
local<-rbindlist(local,fill=TRUE)

tab<-merge(core,co,by=c("locus","chr","start","stop","phen1","phen2"),all.x=TRUE,suffixes=c("_prespecified",""));tab<-merge(tab,local,by="locus",all.x=TRUE)
if(nrow(sens)){ss<-sens[,.(sensitivity_min_h4=min(max_pp_h4,na.rm=TRUE),sensitivity_all_shared=all(has_shared),n_sensitivity_settings=.N),by=.(locus,phen1,phen2)];tab<-merge(tab,ss,by=c("locus","phen1","phen2"),all.x=TRUE)}
if(nrow(du))tab<-merge(tab,du,by=c("locus","phen1","phen2"),all.x=TRUE)
if(nrow(qtl)){qq<-qtl[screen_pass==TRUE,.(qtl_screen_count=.N),by=.(locus,trait)];q1<-copy(qq);setnames(q1,c("trait","qtl_screen_count"),c("phen1","qtl_screen_count_phen1"));q2<-copy(qq);setnames(q2,c("trait","qtl_screen_count"),c("phen2","qtl_screen_count_phen2"));tab<-merge(tab,q1,by=c("locus","phen1"),all.x=TRUE);tab<-merge(tab,q2,by=c("locus","phen2"),all.x=TRUE)}
for(n in c("qtl_screen_count_phen1","qtl_screen_count_phen2"))if(!n%in%names(tab))tab[,(n):=0L]else tab[is.na(get(n)),(n):=0L]
if(nrow(rep)){rr<-rep[mapping_relation=="exact"&regional_bh_q<=.05&distance_clump_lead==TRUE,.(pigbiobank_exact_support=TRUE,best_pigbiobank_q=min(regional_bh_q)),by=.(locus,primary_trait)];r1<-copy(rr);setnames(r1,c("primary_trait","pigbiobank_exact_support","best_pigbiobank_q"),c("phen1","pigbiobank_exact_phen1","pigbiobank_q_phen1"));r2<-copy(rr);setnames(r2,c("primary_trait","pigbiobank_exact_support","best_pigbiobank_q"),c("phen2","pigbiobank_exact_phen2","pigbiobank_q_phen2"));tab<-merge(tab,r1,by=c("locus","phen1"),all.x=TRUE);tab<-merge(tab,r2,by=c("locus","phen2"),all.x=TRUE)}
for(n in c("pigbiobank_exact_phen1","pigbiobank_exact_phen2"))if(!n%in%names(tab))tab[,(n):=FALSE]else tab[is.na(get(n)),(n):=FALSE]
if(nrow(f2)&&all(c("locus","trait")%in%names(f2))){ff<-unique(f2[,.(locus,trait,component,variant_norm)]);fc<-ff[,.(f2_component_variant_support=.N),by=.(locus,trait)];f1<-copy(fc);setnames(f1,c("trait","f2_component_variant_support"),c("phen1","f2_support_phen1"));f22<-copy(fc);setnames(f22,c("trait","f2_component_variant_support"),c("phen2","f2_support_phen2"));tab<-merge(tab,f1,by=c("locus","phen1"),all.x=TRUE);tab<-merge(tab,f22,by=c("locus","phen2"),all.x=TRUE)}
for(n in c("f2_support_phen1","f2_support_phen2"))if(!n%in%names(tab))tab[,(n):=0L]else tab[is.na(get(n)),(n):=0L]
if(!"sensitivity_all_shared"%in%names(tab))tab[,sensitivity_all_shared:=FALSE];if(!"has_shared_duroc"%in%names(tab))tab[,has_shared_duroc:=FALSE]
tab[,local_direction:=fifelse(local_rho>0,"synergistic",fifelse(local_rho<0,"antagonistic","unresolved"))]
tab[,direction_consistency:=fifelse(favourable_direction%in%c("synergistic","antagonistic")&local_direction==favourable_direction,"concordant",fifelse(favourable_direction%in%c("synergistic","antagonistic"),"discordant","not_evaluable"))]
tab[,evidence_tier:=fcase(has_shared==TRUE&sensitivity_all_shared==TRUE&has_shared_duroc==TRUE&classification=="shared_only"&direction_consistency=="concordant","A1 robust shared-only",
  has_shared==TRUE&sensitivity_all_shared==TRUE&has_shared_duroc==TRUE&classification=="mixed"&direction_consistency=="concordant","A2 robust shared component in mixed locus",
  has_shared==TRUE&sensitivity_all_shared==TRUE&has_shared_duroc==TRUE&direction_consistency=="discordant","A3 robust sharing; direction unresolved",
  has_shared==TRUE&sensitivity_all_shared==TRUE&has_shared_duroc!=TRUE,"B LD-panel-sensitive",
  has_shared==TRUE,"C shared component requires sensitivity support",default="D unresolved")]
tab[,interpretation:=fcase(direction_consistency=="discordant","Do not claim antagonism/synergy until allele-direction audit is resolved",
  evidence_tier%chin%c("A1 robust shared-only","A2 robust shared component in mixed locus")&local_direction=="antagonistic","Candidate biological trade-off; functional validation required",
  evidence_tier%chin%c("A1 robust shared-only","A2 robust shared component in mixed locus")&local_direction=="synergistic","Concordant pleiotropic opportunity; functional validation required",default="Retain as sensitivity or exploratory result")]
tab[,evidence_rank:=match(evidence_tier,c("A1 robust shared-only","A2 robust shared component in mixed locus","A3 robust sharing; direction unresolved","B LD-panel-sensitive","C shared component requires sensitivity support","D unresolved"))]
setorder(tab,evidence_rank,local_q)
fwrite(tab,file.path(res,"tables/Table1_core_candidates.tsv"),sep="\t",na="NA")

# Main figures: prespecified candidates only; global rg stays in QC supplements because no estimate passed its gate.
p1<-ggplot(tab,aes(reorder(locus,local_rho),local_rho,color=local_direction))+geom_hline(yintercept=0,color="grey60")+geom_pointrange(aes(ymin=local_rho_lower,ymax=local_rho_upper),linewidth=.6)+coord_flip()+scale_color_manual(values=c(synergistic="#1B9E77",antagonistic="#D95F02",unresolved="grey55"))+labs(x=NULL,y="Local genetic correlation (favourable scale)",color="Direction",title="Five prespecified local genetic relationships");savep(p1,"Figure1_core_local_relationships",8,5)
if(nrow(cmp)){prim<-cmp[lambda==.01&p12==1e-5];h4c<-grep("PP.H4",names(prim),value=TRUE)[1];h3c<-grep("PP.H3",names(prim),value=TRUE)[1];prim[,label:=paste(locus,paste(phen1,phen2,sep="/"))]
 p2<-ggplot(prim,aes(get(h3c),get(h4c),color=label))+geom_vline(xintercept=.8,linetype=2,color="grey70")+geom_hline(yintercept=.8,linetype=2,color="grey70")+geom_point(alpha=.75)+facet_wrap(~locus)+coord_equal()+labs(x="PP.H3 for the same component pair",y="PP.H4 for the same component pair",color="Pair",title="Component-resolved colocalisation");savep(p2,"Figure2_component_resolved_coloc",10,7)}
ev_source<-tab[,.(locus,sensitivity_all_shared,has_shared_duroc,pigbiobank_exact_phen1,pigbiobank_exact_phen2,qtl_screen_count_phen1,qtl_screen_count_phen2,f2_support_phen1,f2_support_phen2)]
evidence_columns<-setdiff(names(ev_source),"locus")
for(nm in evidence_columns)set(ev_source,j=nm,value=as.numeric(ev_source[[nm]]))
ev<-melt(ev_source,id.vars="locus",measure.vars=evidence_columns,value.name="value_numeric")
ev[,present:=as.integer(!is.na(value_numeric)&value_numeric>0)]
p3<-ggplot(ev,aes(variable,locus,fill=present))+geom_tile(color="white")+geom_text(aes(label=ifelse(value_numeric>1,as.character(value_numeric),"")),show.legend=FALSE,size=3)+scale_fill_gradient(low="grey95",high="#2166AC",breaks=c(0,1),labels=c("No","Yes"))+theme(axis.text.x=element_text(angle=45,hjust=1))+labs(x=NULL,y=NULL,fill="Evidence",title="Orthogonal evidence by prespecified locus");savep(p3,"Figure3_evidence_matrix",10,5)
if(nrow(qtl)){z<-qtl[,.(max_pp_h4=max(pp_h4,na.rm=TRUE),n_targets=.N),by=.(locus,trait,tissue,qtl_type)];p4<-ggplot(z,aes(tissue,paste(locus,trait,sep=" / "),fill=max_pp_h4))+geom_tile(color="white")+facet_wrap(~qtl_type,scales="free_y")+scale_fill_gradient(low="white",high="#762A83",limits=c(0,1))+theme(axis.text.x=element_text(angle=45,hjust=1))+labs(x=NULL,y=NULL,fill="Screen PP.H4",title="Trait-matched PigGTEx regulatory screen");savep(p4,"Figure4_regulatory_screen",9,max(5,.25*uniqueN(paste(z$locus,z$trait))))}
p5<-ggplot(tab,aes(evidence_tier,reorder(locus,local_rho),color=local_direction))+geom_point(size=4)+geom_text(aes(label=direction_consistency),nudge_x=.08,show.legend=FALSE,size=3)+scale_color_manual(values=c(synergistic="#1B9E77",antagonistic="#D95F02",unresolved="grey55"))+theme(axis.text.x=element_text(angle=25,hjust=1))+labs(x=NULL,y=NULL,color="Local direction",title="Candidate-level conclusion after component and LD audits");savep(p5,"Figure5_candidate_conclusions",10,5)

# Supplementary figures and exact plotted data.
if(nrow(sens)){p<-ggplot(sens,aes(factor(p12),max_pp_h4,color=factor(lambda),group=interaction(locus,phen1,phen2,lambda)))+geom_line()+geom_point()+facet_wrap(~locus)+geom_hline(yintercept=.8,linetype=2)+labs(x="p12",y="Maximum component PP.H4",color="LD shrinkage");savep(p,"FigureS1_coloc_sensitivity",9,6,TRUE)}
if(nrow(du)){d<-merge(co[,.(locus,phen1,phen2,max_pp_h4)],du[,.(locus,phen1,phen2,max_pp_h4_duroc)],by=c("locus","phen1","phen2"));p<-ggplot(d,aes(max_pp_h4,max_pp_h4_duroc,label=locus))+geom_abline(slope=1,intercept=0,linetype=2)+geom_hline(yintercept=.8,linetype=3)+geom_vline(xintercept=.8,linetype=3)+geom_point(size=3)+geom_text(nudge_y=.04,show.legend=FALSE)+coord_equal(xlim=c(0,1),ylim=c(0,1))+labs(x="PigGTEx LD max PP.H4",y="Duroc LD max PP.H4");savep(p,"FigureS2_matched_LD_sensitivity",6,6,TRUE)}
if(nrow(cs)){cc<-unique(cs,by=c("locus","trait","component","SNP"))[,.(credible_set_size=.N),by=.(locus,trait,component)];p<-ggplot(cc,aes(credible_set_size,fill=trait))+geom_histogram(bins=20)+facet_wrap(~trait,scales="free_y")+labs(x="Deduplicated 95% credible-set size",y="Components");savep(p,"FigureS3_credible_set_sizes",8,5,TRUE)}
if(nrow(qtl)){p<-ggplot(qtl,aes(pp_h4,fill=tissue))+geom_histogram(bins=25)+facet_wrap(~qtl_type)+geom_vline(xintercept=.8,linetype=2)+labs(x="Single-signal screening PP.H4",y="Targets");savep(p,"FigureS4_QTL_screen",8,5,TRUE)}
if(nrow(rep)){r<-rep[mapping_relation%chin%c("exact","related")];p<-ggplot(r,aes(pigbiobank_trait,locus,fill=-log10(pmax(regional_bonferroni_p,1e-300))))+geom_tile()+facet_wrap(~mapping_relation,scales="free_x")+scale_fill_gradient(low="white",high="#B2182B")+theme(axis.text.x=element_text(angle=60,hjust=1))+labs(x=NULL,y=NULL,fill="-log10 regional Bonferroni P");savep(p,"FigureS5_PigBiobank_corrected_recurrence",11,6,TRUE)}
if(nrow(f2)&&all(c("locus","trait","phenotype_id")%in%names(f2))){ff<-unique(f2[,.(locus,trait,phenotype_id,qtl_type)]);p<-ggplot(ff,aes(qtl_type,paste(locus,trait,sep=" / "),fill=after_stat(count)))+geom_count()+labs(x=NULL,y=NULL,size="Variant-gene overlaps",title="F2 component-aware support (direction not assumed)");savep(p,"FigureS6_F2_component_support",8,5,TRUE)}

# Window concordance is based on matched, overlapping windows, not pooled violin distributions.
wc<-list();lava_required<-c("locus","chr","start","stop","phen1","phen2","rho");primary<-if(all(lava_required%in%names(lava)))lava[chr%in%core$chr]else data.table()
for(w in c(500000,2000000)){
  alt<-read0(file.path(base,sprintf("results/local/lava_%s.bivar.tsv",w)))
  if(!nrow(primary)||!all(lava_required%in%names(alt))||!nrow(alt)){warning("Skipping unavailable LAVA window sensitivity table: ",w);next}
  for(i in seq_len(nrow(primary))){x<-primary[i];z<-alt[chr==x$chr&pairkey(phen1,phen2)==pairkey(x$phen1,x$phen2)&start<=x$stop&stop>=x$start];if(nrow(z)){z[,ov:=pmax(0,pmin(stop,x$stop)-pmax(start,x$start)+1)];z<-z[order(-ov)][1];wc[[length(wc)+1]]<-data.table(primary_locus=x$locus,phen1=x$phen1,phen2=x$phen2,rho_1mb=x$rho,comparison_window=w,rho_comparison=z$rho)}}
}
wc<-rbindlist(wc,fill=TRUE);if(nrow(wc)){p<-ggplot(wc,aes(rho_1mb,rho_comparison,color=factor(comparison_window)))+geom_abline(slope=1,intercept=0,linetype=2)+geom_point(alpha=.6)+facet_wrap(~comparison_window)+labs(x="1-Mb local rho",y="Matched-window local rho",color="Window bp");savep(p,"FigureS7_LAVA_matched_window_concordance",9,5,TRUE);fwrite(wc,file.path(res,"tables/ST_HF7_LAVA_matched_window_concordance.tsv"),sep="\t")}
if(nrow(cmp)){ca<-cmp[lambda==.01&p12==1e-5,.(n_component_pairs=.N,n_shared=sum(has_shared_component),n_linked=sum(has_linked_component)),by=.(locus,phen1,phen2)];p<-ggplot(ca,aes(n_component_pairs,locus,fill=n_shared))+geom_col()+labs(x="Evaluated component pairs",y=NULL,fill="Shared pairs");savep(p,"FigureS8_component_audit",7,5,TRUE)}

fwrite(co,file.path(res,"tables/ST_HF1_coloc_summary.tsv"),sep="\t");fwrite(cmp,file.path(res,"tables/ST_HF2_component_summary.tsv"),sep="\t");fwrite(sens,file.path(res,"tables/ST_HF3_coloc_sensitivity.tsv"),sep="\t");fwrite(du,file.path(res,"tables/ST_HF4_duroc_sensitivity.tsv"),sep="\t");fwrite(qtl,file.path(res,"tables/ST_HF5_qtl_screen.tsv"),sep="\t");fwrite(rep,file.path(res,"tables/ST_HF6_pigbiobank_replication.tsv"),sep="\t");fwrite(f2,file.path(res,"tables/ST_HF8_f2_support.tsv"),sep="\t");fwrite(cs,file.path(res,"tables/ST_HF9_credible_sets.tsv"),sep="\t")
