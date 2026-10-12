#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc)})

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 9) stop("Usage: run_full_coloc.R <molqtl.gz> <loci.tsv> <gwas_dir> <qtl_type> <summary.tsv> <leads.tsv> <min_shared> <analysis_label> <candidate.tsv>")
mol_path <- args[1]; loci_path <- args[2]; gwas_dir <- args[3]; qtl_type <- args[4]
summary_out <- args[5]; leads_out <- args[6]; min_shared <- as.integer(args[7]); analysis_label <- args[8]
candidate_path <- args[9]

pick <- function(nms, choices, required=TRUE) {
  idx <- match(tolower(choices), tolower(nms)); idx <- idx[!is.na(idx)]
  if (!length(idx)) { if (required) stop("Missing column; expected one of ",paste(choices,collapse=",")); return(NA_character_) }
  nms[idx[1]]
}
comp <- function(x) chartr("ACGT", "TGCA", toupper(x))

std_gwas <- function(path) {
  x <- fread(path); nms <- names(x)
  snp <- pick(nms,c("SNP","ID","variant_ID","variant_id")); chr <- pick(nms,c("CHR","chrom","Chr"),FALSE)
  bp <- pick(nms,c("BP","POS","bp","position"),FALSE); a1 <- pick(nms,c("A1","EA","effect_allele"))
  a2 <- pick(nms,c("A2","OA","NEA","other_allele")); be <- pick(nms,c("BETA","b","beta"))
  se <- pick(nms,c("SE","se")); pv <- pick(nms,c("P","p","pval","p_value")); af <- pick(nms,c("MAF","AF","EAF","A1_FREQ","Freq"),FALSE)
  nn <- pick(nms,c("N","n","NOBS","sample_size"),FALSE)
  y <- data.table(snp=as.character(x[[snp]]), a1=toupper(as.character(x[[a1]])), a2=toupper(as.character(x[[a2]])),
                  beta=as.numeric(x[[be]]), se=as.numeric(x[[se]]), p_gwas=as.numeric(x[[pv]]))
  if (!is.na(chr)) y[,chr:=as.integer(x[[chr]])] else y[,chr:=as.integer(sub("^(?:chr)?([0-9]+)[_:].*$","\\1",snp,perl=TRUE))]
  if (!is.na(bp)) y[,bp:=as.integer(x[[bp]])] else y[,bp:=as.integer(sub("^(?:chr)?[0-9]+[_:]([0-9]+).*$","\\1",snp,perl=TRUE))]
  if (!is.na(af)) y[,af_gwas:=as.numeric(x[[af]])] else y[,af_gwas:=NA_real_]
  if (!is.na(nn)) y[,n:=as.numeric(x[[nn]])] else y[,n:=NA_real_]
  y <- y[is.finite(chr)&is.finite(bp)&is.finite(beta)&is.finite(se)&se>0&is.finite(p_gwas)&p_gwas>0&p_gwas<=1]
  setorder(y,chr,bp,p_gwas); unique(y,by=c("chr","bp","a1","a2"))
}

align_group <- function(g,m) {
  z <- merge(g,m,by=c("chr","bp"),suffixes=c("_gwas","_mol"),allow.cartesian=FALSE)
  z[,orientation:=fcase(
    a1==alt & a2==ref, "DIRECT",
    a1==ref & a2==alt, "SWAP",
    comp(a1)==alt & comp(a2)==ref, "STRAND",
    comp(a1)==ref & comp(a2)==alt, "STRAND_SWAP",
    default="MISMATCH")]
  z <- z[orientation!="MISMATCH"]
  z[orientation %chin% c("SWAP","STRAND_SWAP"),beta:=-beta]
  z[,maf_g:=pmin(af_gwas,1-af_gwas)]; z[,maf_m:=pmin(af_mol,1-af_mol)]
  z <- z[is.finite(maf_g)&is.finite(maf_m)&maf_g>0&maf_g<=.5&maf_m>0&maf_m<=.5]
  z <- z[abs(maf_g-maf_m)<=0.20]
  z[,snp_key:=paste(chr,bp,ref,alt,sep=":")]
  setorder(z,p_gwas); unique(z,by="snp_key")
}

dir.create(dirname(summary_out),recursive=TRUE,showWarnings=FALSE)
molecular <- tryCatch(fread(mol_path),error=function(e)data.table())
loci <- fread(loci_path); candidates <- fread(candidate_path,fill=TRUE)
if (!nrow(molecular)) {
  fwrite(data.table(),summary_out,sep="\t"); fwrite(data.table(),leads_out,sep="\t")
  cat("V23_COLOC_SKIPPED_EMPTY=",mol_path,"\n",sep=""); quit(status=0)
}
molecular[,`:=`(chr=as.integer(chr),bp=as.integer(bp),af=as.numeric(af),slope=as.numeric(slope),
                 slope_se=as.numeric(slope_se),pval_nominal=as.numeric(pval_nominal),ref=toupper(ref),alt=toupper(alt))]
molecular <- molecular[is.finite(slope)&is.finite(slope_se)&slope_se>0&is.finite(pval_nominal)&pval_nominal>0&pval_nominal<=1]

gwas_cache <- new.env(parent=emptyenv())
get_gwas <- function(trait) {
  if (!exists(trait,envir=gwas_cache,inherits=FALSE)) {
    path <- file.path(gwas_dir,paste0(trait,".lava.tsv.gz"))
    if (!file.exists(path)) stop("Missing GWAS: ",path)
    assign(trait,std_gwas(path),envir=gwas_cache)
  }
  get(trait,envir=gwas_cache,inherits=FALSE)
}

summaries <- list(); leads <- list(); k <- 0L; j <- 0L
for (ii in seq_len(nrow(loci))) {
  loc <- loci[ii]
  mm0 <- molecular[locus==loc$locus]
  if (!nrow(mm0)) next
  for (trait in c(loc$trait1,loc$trait2)) {
    gg <- get_gwas(trait)[chr==loc$chr & bp>=loc$start & bp<=loc$end]
    groups <- unique(mm0[,.(tissue,phenotype_id,gene_id,gene_symbol,gene_biotype,candidate_class)])
    for (rr in seq_len(nrow(groups))) {
      gr <- groups[rr]
      mm <- mm0[tissue==gr$tissue & phenotype_id==gr$phenotype_id,
                .(chr,bp,ref,alt,af_mol=af,beta_mol=slope,se_mol=slope_se,p_mol=pval_nominal,variant_id)]
      z <- align_group(copy(gg),mm)
      base <- data.table(analysis=analysis_label,qtl_type=qtl_type,locus=loc$locus,trait=trait,tissue=gr$tissue,
                         phenotype_id=gr$phenotype_id,gene_id=gr$gene_id,gene_symbol=gr$gene_symbol,
                         gene_biotype=gr$gene_biotype,candidate_class=gr$candidate_class,n_shared=nrow(z),
                         n_direct=sum(z$orientation=="DIRECT"),n_swap=sum(z$orientation=="SWAP"),
                         n_strand=sum(z$orientation %chin% c("STRAND","STRAND_SWAP")),
                         median_abs_maf_diff=if(nrow(z))median(abs(z$maf_g-z$maf_m))else NA_real_,
                         min_molqtl_p=if(nrow(z))min(z$p_mol)else NA_real_)
      if (nrow(z)<min_shared) {
        k<-k+1L; summaries[[k]]<-cbind(base,data.table(p12=1e-5,PP.H0=NA_real_,PP.H1=NA_real_,PP.H2=NA_real_,PP.H3=NA_real_,PP.H4=NA_real_,H4_over_H3H4=NA_real_,status="NOT_TESTABLE_SHARED_VARIANTS"))
        next
      }
      d1 <- list(beta=z$beta,varbeta=z$se^2,snp=z$snp_key,position=z$bp,type="quant",MAF=z$maf_g)
      if (any(is.finite(z$n))) d1$N <- median(z$n[is.finite(z$n)]) else d1$sdY <- 1
      d2 <- list(beta=z$beta_mol,varbeta=z$se_mol^2,snp=z$snp_key,position=z$bp,type="quant",sdY=1,MAF=z$maf_m)
      for (prior in c(1e-6,1e-5,1e-4)) {
        fit <- tryCatch(coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=prior),error=function(e)e)
        if (inherits(fit,"error")) {
          k<-k+1L; summaries[[k]]<-cbind(base,data.table(p12=prior,PP.H0=NA_real_,PP.H1=NA_real_,PP.H2=NA_real_,PP.H3=NA_real_,PP.H4=NA_real_,H4_over_H3H4=NA_real_,status=paste0("ERROR_",conditionMessage(fit))))
          next
        }
        s <- fit$summary; h4 <- unname(s["PP.H4.abf"]); h3 <- unname(s["PP.H3.abf"]); ratio <- h4/(h3+h4)
        status <- ifelse(h4>=.8 & ratio>=.8,"PASS_STRONG",ifelse(h4>=.5,"SUPPORTIVE","NO_STRONG_COLOC"))
        k<-k+1L; summaries[[k]]<-cbind(base,data.table(p12=prior,PP.H0=unname(s["PP.H0.abf"]),PP.H1=unname(s["PP.H1.abf"]),PP.H2=unname(s["PP.H2.abf"]),PP.H3=h3,PP.H4=h4,H4_over_H3H4=ratio,status=status))
        if (prior==1e-5) {
          # coloc::coloc.abf() normally returns SNP.PP.H4 in fit$results.
          # Always address it through the result table; a bare SNP.PP.H4 symbol
          # is not visible inside base data.frame `[` and caused v23.0.1 to stop.
          rr_fit <- as.data.table(fit$results)
          pp_col <- pick(names(rr_fit),c("SNP.PP.H4","SNP.PP.H4.abf"),FALSE)
          if (!is.na(pp_col)) {
            pp <- suppressWarnings(as.numeric(rr_fit[[pp_col]]))
          } else {
            # Compatibility fallback for coloc versions that expose only the
            # two per-dataset log-ABFs.  This is P(SNP | H4), normalized over
            # the variants, and is equivalent to the usual SNP.PP.H4 column.
            l1_col <- pick(names(rr_fit),c("lABF.df1"),FALSE)
            l2_col <- pick(names(rr_fit),c("lABF.df2"),FALSE)
            if (!is.na(l1_col) && !is.na(l2_col)) {
              joint <- as.numeric(rr_fit[[l1_col]]) + as.numeric(rr_fit[[l2_col]])
              joint <- joint - max(joint[is.finite(joint)])
              pp <- exp(joint) / sum(exp(joint[is.finite(joint)]))
            } else {
              pp <- rep(NA_real_,nrow(rr_fit))
            }
          }
          if (nrow(rr_fit) && any(is.finite(pp))) {
            top_i <- which.max(replace(pp,!is.finite(pp),-Inf))
            top <- rr_fit[top_i]
            top_pp <- pp[top_i]
            zz <- z[snp_key==as.character(top$snp)]
            if (nrow(zz)) {
              j<-j+1L; leads[[j]]<-data.table(analysis=analysis_label,qtl_type=qtl_type,locus=loc$locus,trait=trait,tissue=gr$tissue,
                 phenotype_id=gr$phenotype_id,gene_id=gr$gene_id,gene_symbol=gr$gene_symbol,candidate_class=gr$candidate_class,
                 lead_variant=as.character(top$snp),lead_bp=as.integer(top$position),SNP_PP_H4=top_pp,
                 gwas_beta=zz$beta[1],gwas_p=zz$p_gwas[1],molqtl_beta=zz$beta_mol[1],molqtl_p=zz$p_mol[1],
                 orientation=zz$orientation[1],lead_status="PASS")
            }
          } else {
            warning(sprintf("No per-SNP H4 posterior available: %s %s %s %s %s",
                            qtl_type,loc$locus,trait,gr$tissue,gr$phenotype_id))
          }
        }
      }
    }
  }
}
ans <- rbindlist(summaries,fill=TRUE)
if (nrow(ans)) {
  ans[,molqtl_q:=p.adjust(min_molqtl_p,method="BH"),by=.(analysis,qtl_type,locus,tissue)]
  ans[,multiplicity_class:=ifelse(candidate_class=="PREREGISTERED","PREREGISTERED_HYPOTHESIS","REGIONAL_DISCOVERY_FDR")]
  ans[,strong_final:=p12==1e-5 & status=="PASS_STRONG" & (candidate_class=="PREREGISTERED" | molqtl_q<=.05)]
}
fwrite(ans,summary_out,sep="\t",na="NA")
fwrite(rbindlist(leads,fill=TRUE),leads_out,sep="\t",na="NA")
cat(sprintf("V23_COLOC_COMPLETE type=%s rows=%d leads=%d out=%s\n",qtl_type,nrow(ans),length(leads),summary_out))

