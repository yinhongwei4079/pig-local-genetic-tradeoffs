#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag) {
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) stop(paste("Missing required argument", flag))
  args[[index + 1]]
}
options <- list(`v11-root` = arg_value("--v11-root"), `v12-root` = arg_value("--v12-root"))

v11 <- file.path(options$`v11-root`, "results")
res <- file.path(options$`v12-root`, "results")
td <- file.path(res, "tables")
main_dir <- file.path(res, "figures", "main")
supp_dir <- file.path(res, "figures", "supplementary")
dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

font_family <- "Arial"
theme_set(
  theme_bw(base_size = 11, base_family = font_family) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "#ECECEC", linewidth = 0.25),
      strip.background = element_rect(fill = "#E8EEF4", color = "#B8C7D9"),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 12),
      legend.position = "right"
    )
)

save2 <- function(plot, path, width = 8, height = 5) {
  ggsave(paste0(path, ".pdf"), plot, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(path, ".png"), plot, width = width, height = height, dpi = 320)
}

candidate_order <- c("P1L0136", "P1L0025", "P1L0229", "P1L0022", "P1L0055")
candidate_colors <- c(
  "P1L0136" = "#D55E00",
  "P1L0025" = "#0072B2",
  "P1L0229" = "#009E73",
  "P1L0022" = "#CC79A7",
  "P1L0055" = "#E69F00"
)
direction_colors <- c("antagonistic" = "#D55E00", "synergistic" = "#0072B2")
support_colors <- c("Absent" = "#F0F0F0", "Limited" = "#F0E442", "Moderate" = "#56B4E9", "Strong" = "#009E73")

candidate <- fread(file.path(td, "Table1_v12_candidate_ranking.tsv"))
candidate[, locus := factor(locus, levels = candidate_order)]
candidate[, pair := paste(phen1, phen2, sep = "-")]
candidate[, plot_label := paste0(as.integer(candidate_rank), ". ", locus, " (", pair, ") - ", article_role_v12)]

# Main Figure 1: LAVA sensitivity with uncertainty and redundant non-color encodings.
lava <- fread(file.path(td, "ST_V12_01_LAVA_window_sensitivity.tsv"))
lava[, locus := factor(candidate_locus, levels = candidate_order)]
lava[, label := paste(candidate_locus, paste(phen1, phen2, sep = "-"))]
label_order <- unique(lava[order(match(candidate_locus, candidate_order)), label])
lava[, label := factor(label, levels = label_order)]
lava[, window := factor(window_bp / 1e6, levels = c(0.5, 1, 2), labels = c("0.5 Mb", "1 Mb", "2 Mb"))]
p1 <- ggplot(lava[status == "estimated"], aes(window, rho, group = label, color = candidate_locus, linetype = label, shape = label)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_errorbar(aes(ymin = rho_lower, ymax = rho_upper), width = 0.08, linewidth = 0.5) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.6, fill = "white") +
  scale_color_manual(values = candidate_colors, name = "Candidate") +
  labs(
    x = "Fixed LAVA window",
    y = "Local genetic correlation",
    linetype = "Candidate and trait pair",
    shape = "Candidate and trait pair",
    title = "Local genetic correlation is directionally stable across window definitions"
  ) +
  guides(color = "none", linetype = guide_legend(override.aes = list(color = unname(candidate_colors[candidate_order]))))
save2(p1, file.path(main_dir, "Figure1_LAVA_window_sensitivity"), 9.2, 5.6)

# Main Figure 2: distance and credible-set overlap are displayed directly; H4 is not reused as a size scale.
alignment <- fread(file.path(td, "ST_V12_02_component_alignment_publication.tsv"))
alignment[, locus := factor(locus, levels = candidate_order)]
alignment[, label := paste0(locus, " (", phen1, "-", phen2, ")")]
alignment[, label := factor(label, levels = rev(alignment[order(match(as.character(locus), candidate_order)), label]))]
status_levels <- c("Partially aligned shared lead", "Nearby component within 250 kb", "Regional component within 1 Mb", "Different subregion")
status_colors <- c(
  "Partially aligned shared lead" = "#0072B2",
  "Nearby component within 250 kb" = "#009E73",
  "Regional component within 1 Mb" = "#E69F00",
  "Different subregion" = "#999999"
)
alignment[, cross_ld_interpretation := factor(cross_ld_interpretation, levels = status_levels)]
status_short <- c(
  "Partially aligned shared lead" = "Partial alignment",
  "Nearby component within 250 kb" = "Nearby <=250 kb",
  "Regional component within 1 Mb" = "Regional <=1 Mb",
  "Different subregion" = "Different subregion"
)
p2a <- ggplot(alignment, aes(max_distance_mb, label, color = cross_ld_interpretation)) +
  geom_vline(xintercept = c(0.25, 1), linetype = c(3, 2), color = "grey55") +
  geom_point(size = 3.8) +
  geom_text(aes(label = sprintf("%.3f", max_distance_mb)), nudge_y = 0.20, size = 3, show.legend = FALSE) +
  scale_color_manual(values = status_colors, labels = status_short, drop = FALSE) +
  scale_x_continuous(limits = c(0, 2.5), breaks = c(0, 0.25, 0.5, 1, 1.5, 2, 2.5)) +
  labs(x = "Maximum matched-component lead distance (Mb)", y = NULL, color = "Cross-LD interpretation", title = "A. Lead distance") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.position = "bottom")

jaccard <- melt(
  alignment[, .(locus, label, cross_ld_interpretation, trait1 = aligned_cs_jaccard_trait1, trait2 = aligned_cs_jaccard_trait2)],
  id.vars = c("locus", "label", "cross_ld_interpretation"),
  variable.name = "trait_index",
  value.name = "jaccard"
)
jaccard[, trait_index := factor(trait_index, levels = c("trait1", "trait2"), labels = c("Trait 1", "Trait 2"))]
p2b <- ggplot(jaccard, aes(jaccard, label, color = cross_ld_interpretation, shape = trait_index)) +
  geom_point(size = 3.2, position = position_dodge(width = 0.35)) +
  scale_color_manual(values = status_colors, labels = status_short, drop = FALSE, guide = "none") +
  scale_x_continuous(limits = c(0, 0.25), breaks = seq(0, 0.25, 0.05)) +
  labs(x = "Credible-set Jaccard overlap", y = NULL, color = "Cross-LD interpretation", shape = "Trait", title = "B. Credible-set overlap") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom")
p2 <- (p2a + p2b + plot_layout(widths = c(1.45, 1))) +
  plot_annotation(title = "Cross-LD evidence is component-resolved rather than region-maximized")
save2(p2, file.path(main_dir, "Figure2_component_alignment"), 12, 6.1)

# Main Figure 3: categorical evidence only. Different evidence types are never placed on a shared continuous scale.
evidence <- fread(file.path(td, "ST_V12_03_categorical_evidence_matrix.tsv"))
evidence[, locus := factor(locus, levels = rev(candidate_order))]
domain_levels <- c("LAVA window stability", "Primary colocalization", "Cross-LD alignment", "QTL mechanism", "PigBiobank recurrence")
evidence[, evidence_domain := factor(evidence_domain, levels = domain_levels)]
evidence[, support_level := factor(support_level, levels = c("Absent", "Limited", "Moderate", "Strong"))]
p3 <- ggplot(evidence, aes(evidence_domain, locus, fill = support_level)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = display_label), size = 2.75, lineheight = 0.9) +
  scale_fill_manual(values = support_colors, drop = FALSE) +
  labs(x = NULL, y = NULL, fill = "Support category", title = "Evidence categories for the five core candidates") +
  theme(axis.text.x = element_text(angle = 22, hjust = 1), panel.grid = element_blank())
save2(p3, file.path(main_dir, "Figure3_categorical_evidence_matrix"), 10.5, 5.7)

# Main Figure 4: deterministic subset (all high plus the best additional moderate mechanism per locus).
qrep <- fread(file.path(td, "ST_V12_04_representative_QTL.tsv"))
qrep[, gene_display := fifelse(!is.na(gene_name) & gene_name != "" & gene_name != gene_id, gene_name, gene_id)]
qrep[, target := paste0(gene_display, " | ", trait, " ", qtl_type)]
qrep[, locus := factor(locus, levels = candidate_order)]
qrep[, mechanism_evidence := factor(mechanism_evidence, levels = c("moderate", "high"))]
qrep[, target := factor(target, levels = rev(unique(target)))]
p4 <- ggplot(qrep, aes(tissue, target, color = mechanism_evidence, size = pp_h4)) +
  geom_point(alpha = 0.95) +
  facet_grid(locus ~ ., scales = "free_y", space = "free_y", drop = TRUE) +
  scale_color_manual(values = c("moderate" = "#E69F00", "high" = "#0072B2"), drop = FALSE) +
  scale_size_continuous(range = c(3.5, 7), limits = c(0.8, 1), breaks = c(0.8, 0.9, 1.0)) +
  labs(x = "PigGTEx tissue", y = NULL, color = "Mechanism evidence", size = "QTL coloc H4", title = "Representative QTL mechanisms selected by a pre-specified rule") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save2(p4, file.path(main_dir, "Figure4_representative_QTL_mechanisms"), 10, 7.2)

# Main Figure 5: editorial priority is displayed explicitly and is not converted into a composite score.
ranked <- copy(candidate)[order(candidate_rank)]
ranked[, plot_label := factor(plot_label, levels = rev(plot_label))]
p5 <- ggplot(ranked, aes(local_rho, plot_label, color = local_direction)) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.5) +
  geom_segment(aes(x = local_rho_lower, xend = local_rho_upper, yend = plot_label), linewidth = 1.0) +
  geom_point(size = 4.0) +
  scale_color_manual(values = direction_colors) +
  scale_x_continuous(limits = c(-0.85, 1.02), breaks = seq(-0.75, 1, 0.25)) +
  labs(x = "Local genetic correlation at the primary 1-Mb window", y = NULL, color = "Direction", title = "Candidate priority and local genetic correlation") +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom")
save2(p5, file.path(main_dir, "Figure5_candidate_priority_forest"), 10.5, 5.8)

# Supplementary Figure 1: primary-reference coloc parameter sensitivity.
sens <- fread(file.path(td, "ST_V12_12_primary_parameter_sensitivity.tsv"))
sens[, setting := paste0("lambda=", lambda, "; p12=", format(p12, scientific = TRUE))]
sens[, label := paste(locus, paste(phen1, phen2, sep = "-"))]
sens[, locus := factor(locus, levels = candidate_order)]
sens_label_colors <- setNames(unname(candidate_colors[as.character(sens[!duplicated(label), locus])]), sens[!duplicated(label), label])
ps1 <- ggplot(sens, aes(setting, max_pp_h4, group = label, color = label, shape = label)) +
  geom_hline(yintercept = 0.8, linetype = 2, color = "grey50") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  scale_color_manual(values = sens_label_colors) +
  labs(x = NULL, y = "Maximum H4", color = "Candidate and trait pair", shape = "Candidate and trait pair", title = "Primary-reference parameter sensitivity") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save2(ps1, file.path(supp_dir, "FigureS1_parameter_sensitivity"), 9.5, 5.7)

# Supplementary Figure 2: credible-set size distributions by LD reference.
cs <- rbindlist(list(
  fread(file.path(td, "ST_V12_11_primary_credible_sets.tsv"))[, reference := "Primary"],
  fread(file.path(td, "ST_V12_10_Duroc_credible_sets.tsv"))[, reference := "Duroc"]
), fill = TRUE)
cs_summary <- cs[, .(cs_size = uniqueN(SNP)), by = .(reference, locus, trait, component)]
cs_summary[, locus := factor(locus, levels = candidate_order)]
ps2 <- ggplot(cs_summary, aes(reference, cs_size, color = locus)) +
  geom_boxplot(outlier.shape = NA, color = "grey45") +
  geom_jitter(width = 0.12, height = 0, alpha = 0.8) +
  scale_color_manual(values = candidate_colors) +
  scale_y_log10() +
  labs(x = NULL, y = "95% credible-set size (log10 scale)", color = "Candidate", title = "Credible-set sizes by LD reference")
save2(ps2, file.path(supp_dir, "FigureS2_credible_set_sizes"), 7.8, 5.4)

# Supplementary Figure 3: PigBiobank recurrence restricted to the candidate trait pairs.
pb <- fread(file.path(td, "ST_V12_07_PigBiobank_candidate_pair_only.tsv"))
pb[, significance := -log10(pmax(regional_bh_q, 1e-300))]
pb[, locus := factor(locus, levels = candidate_order)]
ps3 <- ggplot(pb, aes(primary_trait, significance, color = mapping_relation)) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey45") +
  geom_point(size = 3.1, alpha = 0.9) +
  facet_wrap(~locus, scales = "free_x") +
  scale_color_manual(values = c("exact" = "#0072B2", "related" = "#E69F00")) +
  labs(x = "Candidate trait", y = "-log10(regional BH q)", color = "Trait mapping", title = "PigBiobank recurrence restricted to candidate traits")
save2(ps3, file.path(supp_dir, "FigureS3_PigBiobank_pair_filtered"), 9.5, 5.7)

# Supplementary Figure 4: all Duroc component comparisons, faceted to remove overplotting; aligned components are highlighted.
components <- fread(file.path(td, "ST_V12_09_all_Duroc_components.tsv"))
components[, plot_h3 := as.numeric(`PP.H3.abf`)]
components[, plot_h4 := as.numeric(`PP.H4.abf`)]
highlight <- alignment[, .(locus = as.character(locus), aligned_duroc_component_pair)]
components <- merge(components, highlight, by = "locus", all.x = TRUE)
components[, is_aligned := component_pair == aligned_duroc_component_pair]
components[, locus := factor(locus, levels = candidate_order)]
ps4 <- ggplot(components, aes(plot_h3, plot_h4)) +
  geom_vline(xintercept = 0.8, linetype = 3, color = "grey55") +
  geom_hline(yintercept = 0.8, linetype = 3, color = "grey55") +
  geom_point(color = "grey55", alpha = 0.22, size = 1.4) +
  geom_point(data = components[is_aligned == TRUE], color = "#D55E00", size = 3.2, shape = 21, fill = "white", stroke = 1.2) +
  facet_wrap(~locus, ncol = 3) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "PP.H3", y = "PP.H4", title = "All Duroc component-pair comparisons; aligned components are highlighted")
save2(ps4, file.path(supp_dir, "FigureS4_all_Duroc_components"), 9.5, 6.8)

# Supplementary Figure 5: complete, annotated 22-mechanism ledger.
qall <- fread(file.path(td, "ST_V12_05_QTL22_annotated.tsv"))
qall[, gene_display := fifelse(!is.na(gene_name) & gene_name != "" & gene_name != gene_id, gene_name, gene_id)]
qall[, target := paste0(gene_display, " | ", trait, " | ", qtl_type)]
qall[, locus := factor(locus, levels = candidate_order)]
qall[, mechanism_evidence := factor(mechanism_evidence, levels = c("screen_only", "moderate", "high"))]
ps5 <- ggplot(qall, aes(tissue, target, color = mechanism_evidence, size = pp_h4)) +
  geom_point(alpha = 0.9) +
  facet_grid(locus ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("screen_only" = "#999999", "moderate" = "#E69F00", "high" = "#0072B2"), drop = FALSE) +
  scale_size_continuous(range = c(2.5, 7), limits = c(0.75, 1), breaks = c(0.8, 0.9, 1.0)) +
  labs(x = "PigGTEx tissue", y = NULL, color = "Mechanism evidence", size = "QTL coloc H4", title = "Complete audited set of 22 QTL mechanisms") +
  theme(axis.text.x = element_text(angle = 28, hjust = 1))
save2(ps5, file.path(supp_dir, "FigureS5_QTL22_complete"), 10.5, 10.5)

cat("V12_FIGURES_COMPLETE\n")
