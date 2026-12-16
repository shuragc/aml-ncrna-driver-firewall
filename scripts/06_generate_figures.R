suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(data.table)
  library(patchwork)
  library(survival)
})
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#f0f2f5", color = "grey70"),
      strip.text = element_text(face = "bold", size = base_size),
      plot.title = element_text(face = "bold", size = base_size + 1.5),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30"),
      legend.position = "bottom"
    )
}

# ===========================================================================
# FIGURE 1: Driver Specificity, TP53 Genomic Confounding, & Driver->Signaling
# ===========================================================================
spec_dt <- fread("results/tables/01_driver_expression_specificity.csv")
spec_dt[, pair := paste0(subtype, "\n(", driver_gene, ")")]
spec_dt[, pair := factor(pair, levels = c(
  "CBFB_MYH11\n(MYH11)", "CBFB_MYH11\n(CBFB)",
  "RUNX1_RUNX1T1\n(RUNX1T1)", "RUNX1_RUNX1T1\n(RUNX1)",
  "NPM1_mut\n(NPM1)", "TP53_mut\n(TP53)"
))]

spec_dt[, show_auc := fifelse(driver_gene %in% c("MYH11", "RUNX1T1") & abs(delta_log2) >= 1.2, sprintf("%.2f", auc_pos_vs_neg), "")]

p1a <- ggplot(spec_dt, aes(x = pair, y = delta_log2, fill = cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_text(aes(label = show_auc),
            position = position_dodge(width = 0.78), vjust = -0.35,
            size = 2.4, fontface = "bold") +
  scale_fill_manual(values = c(BeatAML2 = "#2b5c8f", GSE146173 = "#4d9221", TCGA_LAML = "#d95f02", StJude = "#7570b3")) +
  labs(title = "A. Driver Expression Specificity (4 Bulk Cohorts, n = 1,886)",
       subtitle = "Numbers = AUC (0.95-1.00) for fusion proxies MYH11 & RUNX1T1; WT CBFB drops ~2x",
       x = NULL, y = "Median log2 FC (Subtype+ vs Subtype-)", fill = "Cohort") +
  coord_cartesian(ylim = c(-1.6, 10.8)) +
  theme_pub(9.5) +
  theme(axis.text.x = element_text(size = 8.2))

# Panel B: TP53 mRNA by mutation class & del(17p) in BeatAML2
bm_meta <- fread("data/processed/beataml2_meta.csv")
bm_expr <- fread("data/processed/beataml2_targets_expr.csv")
bm_tp53 <- merge(bm_meta[TP53_mut == 1, .(sample_id, TP53_mut_class, del17p)],
                 bm_expr[, .(sample_id, TP53)], by = "sample_id")
bm_tp53[, mut_lbl := fifelse(TP53_mut_class == "missense", "Missense\n(n=32)",
                     fifelse(TP53_mut_class == "truncating_or_splice", "Truncating/Splice\n(NMD, n=21)", "Other\n(n=2)"))]
bm_tp53 <- bm_tp53[TP53_mut_class %in% c("missense", "truncating_or_splice")]
bm_tp53[, del_lbl := fifelse(del17p == 1, "del(17p)+", "del(17p)-")]

p1b <- ggplot(bm_tp53, aes(x = mut_lbl, y = TP53, fill = del_lbl)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, position = position_dodge(width = 0.75), width = 0.6) +
  geom_jitter(aes(color = del_lbl), position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75), size = 1.8, alpha = 0.85) +
  scale_fill_manual(values = c("del(17p)-" = "#74add1", "del(17p)+" = "#f46d43")) +
  scale_color_manual(values = c("del(17p)-" = "#2166ac", "del(17p)+" = "#b2182b")) +
  labs(title = "B. Genomic Confounding of TP53 mRNA",
       subtitle = "BeatAML2 TP53-mut (n=53): NMD & del(17p) lower TP53",
       x = NULL, y = "TP53 log2(CPM + 1)", fill = "17p Status", color = "17p Status") +
  theme_pub(9.5)

# Panel C: Heatmap of Driver mRNA vs Intracellular Signaling Pathways (adjusted meta-rho)
sig_meta <- fread("results/tables/03_driver_vs_signaling_meta.csv")
sel_pw <- c(
  "HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_DNA_REPAIR", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_P53_PATHWAY", "HALLMARK_APOPTOSIS",
  "PROGENy_MAPK", "PROGENy_PI3K", "PROGENy_TGFb", "PROGENy_Hypoxia", "PROGENy_Trail", "PROGENy_Estrogen",
  "SIG_HOXA_MEIS1", "SIG_LSC_Primitive", "SIG_Myeloid_Mature"
)
hm_dt <- sig_meta[pathway %in% sel_pw]
hm_dt[, col_lbl := paste0(subtype, "\n(", driver_gene, ")")]
hm_dt[, col_lbl := factor(col_lbl, levels = c(
  "NPM1_mut\n(NPM1)", "TP53_mut\n(TP53)",
  "CBFB_MYH11\n(MYH11)", "CBFB_MYH11\n(CBFB)",
  "RUNX1_RUNX1T1\n(RUNX1T1)", "RUNX1_RUNX1T1\n(RUNX1)"
))]
hm_dt[, pw_clean := gsub("^HALLMARK_|^PROGENy_|^SIG_", "", pathway)]
hm_dt[, pw_clean := factor(pw_clean, levels = rev(gsub("^HALLMARK_|^PROGENy_|^SIG_", "", sel_pw)))]
hm_dt[, star := fifelse(meta_fdr_adj < 0.001, "***", fifelse(meta_fdr_adj < 0.01, "**", fifelse(meta_fdr_adj < 0.05, "*", "")))]

p1c <- ggplot(hm_dt, aes(x = col_lbl, y = pw_clean, fill = meta_rho_adj)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = paste0(sprintf("%.2f", meta_rho_adj), star)), size = 2.8) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-0.8, 0.8), oob = scales::squish) +
  labs(title = "C. Driver mRNA vs Intracellular Signaling Activation (4-Cohort Confounder-Adjusted Meta-Rho)",
       subtitle = "Stars denote BH-FDR across pathways (* <0.05, ** <0.01, *** <0.001); adjusted for purity, cell-state, and TP53 mut/del17p",
       x = NULL, y = NULL, fill = "Adjusted\nMeta-Rho") +
  theme_pub(9.5) +
  theme(legend.position = "right")

fig1 <- (p1a | p1b) / p1c + plot_layout(heights = c(1, 1.35))
ggsave("results/figures/Fig1_Driver_Specificity_and_Signaling.png", fig1, width = 13.5, height = 10.5, dpi = 300)
ggsave("results/figures/Fig1_Driver_Specificity_and_Signaling.pdf", fig1, width = 13.5, height = 10.5)

# ===========================================================================
# FIGURE 2: Bulk -> Single-Cell Validation Attrition & MYC/Ribosome Confounding
# ===========================================================================
master <- fread("results/tables/08_master_integrated_bulk_sc_survival.csv")
rob <- master[validation_tier != "Not_Bulk_Robust"]
rob[, pair := paste0(subtype, "\n(", driver_gene, ")")]
rob[, pair := factor(pair, levels = c(
  "NPM1_mut\n(NPM1)", "TP53_mut\n(TP53)",
  "CBFB_MYH11\n(MYH11)", "CBFB_MYH11\n(CBFB)",
  "RUNX1_RUNX1T1\n(RUNX1T1)", "RUNX1_RUNX1T1\n(RUNX1)"
))]
rob[, tier_short := fcase(
  validation_tier == "TierA_Validated_Bulk_AND_SC_WithinState", "Tier A: Validated in SC Within-State",
  validation_tier == "TierB_Bulk_AND_SC_Pseudobulk_Only_(InterPatient_Not_WithinState)", "Tier B: SC Inter-Patient Pseudobulk Only",
  validation_tier == "TierC_Bulk_Sig_BUT_Collapsed_In_SC", "Tier C: Collapsed in SC",
  default = "SC Dropout (<1% det in malignant)"
)]
rob[, tier_short := factor(tier_short, levels = c(
  "Tier A: Validated in SC Within-State",
  "Tier B: SC Inter-Patient Pseudobulk Only",
  "Tier C: Collapsed in SC",
  "SC Dropout (<1% det in malignant)"
))]

tier_cols <- c(
  "Tier A: Validated in SC Within-State" = "#1b9e77",
  "Tier B: SC Inter-Patient Pseudobulk Only" = "#e6ab02",
  "Tier C: Collapsed in SC" = "#d95f02",
  "SC Dropout (<1% det in malignant)" = "#999999"
)

p2a <- ggplot(rob, aes(x = pair, fill = tier_short)) +
  geom_bar(position = "stack", width = 0.68, color = "white") +
  geom_text(stat = "count", aes(label = after_stat(count)), position = position_stack(vjust = 0.5), size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(values = tier_cols) +
  labs(title = "A. Single-Cell Validation Attrition of Bulk-Robust ncRNAs",
       subtitle = "Only NPM1 (9/19) & RUNX1-RUNX1T1 (5/61) yield Tier A hits; TP53 (0/28) & CBFB-MYH11 (0/24) = 0",
       x = NULL, y = "Number of Bulk-Robust Named ncRNAs", fill = NULL) +
  theme_pub(9.5) +
  guides(fill = guide_legend(nrow = 2))

# Panel B: NPM1 MYC + Ribosome Biogenesis Stress Test Dumbbell Plot
myc_dt <- fread("results/tables/05b_npm1_myc_ribo_stress_test.csv")
myc_sum <- myc_dt[, .(
  Raw = mean(rho_raw, na.rm = TRUE),
  Adj_CellState = mean(rho_adj_cellstate, na.rm = TRUE),
  Adj_CellState_MYC_Ribo = mean(rho_adj_cellstate_MYC_Ribo, na.rm = TRUE)
), by = ncRNA]
myc_sum <- myc_sum[order(Raw)]
myc_sum[, ncRNA := factor(ncRNA, levels = ncRNA)]
myc_long <- melt(myc_sum, id.vars = "ncRNA", variable.name = "Model", value.name = "Mean_Rho")
myc_long[, Model := factor(Model, levels = c("Raw", "Adj_CellState", "Adj_CellState_MYC_Ribo"),
                           labels = c("1. Raw Bulk", "2. Adj: Cell-State/Purity", "3. Adj: +MYC & Ribosome"))]

p2b <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(data = myc_sum, aes(x = Raw, xend = Adj_CellState_MYC_Ribo, y = ncRNA, yend = ncRNA),
               color = "grey65", linewidth = 1.1) +
  geom_point(data = myc_long, aes(x = Mean_Rho, y = ncRNA, color = Model), size = 3.2) +
  scale_color_manual(values = c("1. Raw Bulk" = "#d73027", "2. Adj: Cell-State/Purity" = "#fc8d59", "3. Adj: +MYC & Ribosome" = "#2166ac")) +
  labs(title = "B. NPM1-mut Stress Test: MYC/Ribosome Co-Regulation",
       subtitle = "Controlling for MYC & Ribosome collapses DANCR/KTN1-AS1/SNHGs",
       x = "Mean Spearman Rho with NPM1 (4 Cohorts, n = 353)", y = NULL, color = NULL) +
  theme_pub(9.5) +
  guides(color = guide_legend(nrow = 2))

# Panel C: Scatter of Bulk Adj Meta-Rho vs Single-Cell Within-Patient-Within-State Metacell Rho
sc_plot <- rob[is.finite(median_rho_metacell) & pct_det_malig >= 1.0]
sc_plot[, panel := paste0(subtype, " -> ", driver_gene)]
sc_plot[, panel := factor(panel, levels = c(
  "NPM1_mut -> NPM1", "TP53_mut -> TP53",
  "RUNX1_RUNX1T1 -> RUNX1T1", "RUNX1_RUNX1T1 -> RUNX1",
  "CBFB_MYH11 -> CBFB", "CBFB_MYH11 -> MYH11"
))]
# Select key labels to avoid clutter
lbl_genes <- c("GAS5", "SNHG6", "SNHG8", "ZFAS1", "NEAT1", "DANCR", "EPB41L4A-AS1", "MAPKAPK5-AS1",
               "DHRS4-AS1", "NNT-AS1", "NIFK-AS1", "MAST4-AS1", "LINC-PINT", "MCM3AP-AS1", "OIP5-AS1",
               "FTX", "ENTPD1-AS1", "MIR181A1HG", "LINC00649", "KCNQ1OT1", "PROSER2-AS1", "CASC15", "SNHG14", "HCG18",
               "FGD5-AS1", "SBF2-AS1", "LIPE-AS1")
sc_plot[, lbl := fifelse(ncRNA %in% lbl_genes, ncRNA, "")]

p2c <- ggplot(sc_plot, aes(x = meta_rho_adj, y = median_rho_metacell, color = tier_short)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(aes(size = log10(pmax(cpm_malig, 0.5) + 1)), alpha = 0.85) +
  (if (has_repel) {
    ggrepel::geom_text_repel(aes(label = lbl), size = 2.6, max.overlaps = 20, box.padding = 0.28,
                             point.padding = 0.18, show.legend = FALSE, fontface = "bold")
  } else {
    geom_text(aes(label = lbl), size = 2.6, vjust = -0.65, check_overlap = TRUE, show.legend = FALSE, fontface = "bold")
  }) +
  facet_wrap(~ panel, ncol = 3) +
  scale_color_manual(values = tier_cols) +
  scale_size_continuous(range = c(1.8, 5.0)) +
  coord_cartesian(ylim = c(-0.42, 0.36)) +
  labs(title = "C. Bulk Confounder-Adjusted Meta-Rho vs Single-Cell Within-Patient Within-State Metacell Rho (204,681 Malignant Cells)",
       subtitle = "True intracellular co-variation lies in quadrants I & III (Tier A); Bulk artifacts collapse to y ~ 0 (Tier B/C)",
       x = "Bulk Confounder-Adjusted Meta-Rho (4 Cohorts)", y = "SC Within-Patient Within-State Median Metacell Rho",
       color = "Validation Tier", size = "log10(SC CPM+1)") +
  theme_pub(9.5)

fig2 <- (p2a | p2b) / p2c + plot_layout(heights = c(1, 1.35))
ggsave("results/figures/Fig2_Bulk_to_SC_Attrition_and_Confounders.png", fig2, width = 14, height = 11, dpi = 300)
ggsave("results/figures/Fig2_Bulk_to_SC_Attrition_and_Confounders.pdf", fig2, width = 14, height = 11)

# ===========================================================================
# FIGURE 3: Single-Cell Malignant vs Normal Immune Source & LINC00649 Anatomy
# ===========================================================================
mvn <- fread("results/tables/06a_sc_malig_vs_normal_source.csv")
# Focus on drivers + shortlisted named ncRNAs across subtypes
key_source_genes <- unique(c(
  "NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "HOXA9", "MEIS1",
  "LINC00649", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "NEAT1", "MALAT1", "EPB41L4A-AS1",
  "FTX", "MIR181A1HG", "CASC15", "PROSER2-AS1", "ENTPD1-AS1", "KCNQ1OT1", "MCM3AP-AS1", "HCG18",
  "FGD5-AS1", "HOXA10-AS", "DHRS4-AS1", "NNT-AS1", "LINC-PINT", "HLA-F-AS1", "MAST4-AS1"
))
mvn_sub <- mvn[gene %in% key_source_genes & is.finite(log2fc_malig_vs_norm)]
mvn_sub[, is_drv := fifelse(gene %in% c("NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "HOXA9", "MEIS1"), "Driver/TF", "ncRNA")]
mvn_sub[, lbl := fifelse(gene %in% c("LINC00649", "FTX", "NEAT1", "MALAT1", "GAS5", "RUNX1T1", "MYH11", "CBFB", "RUNX1", "HOXA9", "HOXA10-AS", "FGD5-AS1", "LINC-PINT", "CASC15", "MIR181A1HG", "HLA-F-AS1", "ENTPD1-AS1"), gene, "")]

p3a <- ggplot(mvn_sub, aes(x = log2fc_malig_vs_norm, y = pct_det_malig, color = is_drv, shape = is_drv)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.8, alpha = 0.85) +
  (if (has_repel) {
    ggrepel::geom_text_repel(aes(label = lbl), size = 2.5, max.overlaps = 18, box.padding = 0.25, show.legend = FALSE, fontface = "bold")
  } else {
    geom_text(aes(label = lbl), size = 2.5, vjust = -0.6, check_overlap = TRUE, show.legend = FALSE, fontface = "bold")
  }) +
  facet_wrap(~ subtype, ncol = 2) +
  scale_color_manual(values = c("Driver/TF" = "#d95f02", "ncRNA" = "#2b5c8f")) +
  coord_cartesian(ylim = c(-2, 110)) +
  labs(title = "A. Single-Cell Cell-Source Dissection: Malignant Blasts vs Normal Immune Cells",
       subtitle = "Left of 0 = Normal-immune enriched (e.g., LINC00649 in NPM1-mut, LINC-PINT in TP53-mut); Right of 0 = Malignant-enriched",
       x = "log2 Fold-Change (Malignant AML Blasts vs Normal T/B/NK/Plasma)", y = "% Malignant Cells Detected (>0 UMI)",
       color = NULL, shape = NULL) +
  theme_pub(9.5)

# Panel B: LINC00649 full-circle comparison across the 4 AML subtypes (Malignant vs Normal)
linc_dt <- mvn[gene == "LINC00649", .(subtype, Malignant = cpm_malig, Normal_Immune = cpm_norm)]
linc_long <- melt(linc_dt, id.vars = "subtype", variable.name = "Compartment", value.name = "CPM")
linc_long[, subtype := factor(subtype, levels = c("RUNX1_RUNX1T1", "CBFB_MYH11", "TP53_mut", "NPM1_mut"))]

p3b <- ggplot(linc_long, aes(x = subtype, y = CPM, fill = Compartment)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(aes(label = sprintf("%.1f", CPM)), position = position_dodge(width = 0.72), vjust = -0.35, size = 3, fontface = "bold") +
  scale_fill_manual(values = c(Malignant = "#e34a33", Normal_Immune = "#3182bd")) +
  labs(title = "B. Full-Circle Case Study: LINC00649 (chr21q22.11, cis to RUNX1)",
       subtitle = "High in RUNX1-RUNX1T1 blasts (28.6 CPM) & Normal Immune; depleted 3.8x in NPM1-mut (HOXA-high) blasts (3.8 vs 14.5 CPM)",
       x = NULL, y = "Single-Cell Pooled CPM", fill = "Cell Compartment") +
  coord_cartesian(ylim = c(0, 34)) +
  theme_pub(9.5)

fig3 <- p3a / p3b + plot_layout(heights = c(1.5, 0.9))
ggsave("results/figures/Fig3_SingleCell_CellSource_and_LINC00649_Case.png", fig3, width = 12, height = 10, dpi = 300)
ggsave("results/figures/Fig3_SingleCell_CellSource_and_LINC00649_Case.pdf", fig3, width = 12, height = 10)

# ===========================================================================
# FIGURE 4: Survival Forest Plots (Driver mRNA Null vs Pathway/ncRNA Unmediated) + KM
# ===========================================================================
drv_os <- fread("results/tables/07b_driver_and_signaling_os_meta.csv")
nc_os  <- fread("results/tables/07d_ncrna_os_meta.csv")

# Panel A: Forest plot of Driver mRNA OS Meta-HR (exclude sparse unstable CI > 10 from axis, note in subtitle)
d_for <- drv_os[feature_type == "Driver_mRNA" & is.finite(meta_hr) & meta_uci < 10]
d_for[, lbl := sprintf("%s: %s\n(n=%d, ev=%d)", subtype, feature, total_n, total_events)]
d_for[, lbl := factor(lbl, levels = rev(lbl))]

p4a <- ggplot(d_for, aes(x = meta_hr, y = lbl)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = meta_lci, xmax = meta_uci), orientation = "y", width = 0.25, linewidth = 0.8, color = "#4d4d4d") +
  geom_point(size = 3.5, color = "#2b5c8f") +
  geom_text(aes(label = sprintf("HR=%.2f (p=%.2f)", meta_hr, meta_p)), hjust = -0.12, vjust = -0.55, size = 3) +
  scale_x_log10(limits = c(0.28, 4.8)) +
  labs(title = "A. Driver mRNA Expression Itself Does NOT Predict OS",
       subtitle = "3-Cohort Adult Meta-Analysis (Note: RUNX1T1 in BeatAML n=13/4 ev, HR=0.09, p=0.35, wide CI)",
       x = "Meta Hazard Ratio per 1-SD Driver Expression (log scale)", y = NULL) +
  theme_pub(9.5)

# Panel B: Top Prognostic Pathways & ncRNAs (Unadjusted vs Adjusted for Driver mRNA!)
top_nc_os <- rbind(
  nc_os[subtype == "NPM1_mut" & driver_gene == "NPM1" & ncRNA %in% c("NEAT1", "MEG3", "GAS5", "SNHG6", "ZFAS1")],
  nc_os[subtype == "TP53_mut" & driver_gene == "TP53" & ncRNA %in% c("MAST4-AS1", "PROSER2-AS1", "DHRS4-AS1", "NNT-AS1")],
  nc_os[subtype == "CBFB_MYH11" & driver_gene == "MYH11" & ncRNA %in% c("HOXA10-AS", "SNHG12", "KTN1-AS1", "FGD5-AS1")]
)
top_nc_os[, lbl := sprintf("[%s] %s", gsub("_mut", "", subtype), ncRNA)]
top_nc_os[, sig_flag := fifelse(meta_p < 0.05, "Meta p < 0.05", "Not Sig (p >= 0.05)")]
top_nc_os <- top_nc_os[order(subtype, meta_hr)]
top_nc_os[, lbl := factor(lbl, levels = lbl)]

p4b <- ggplot(top_nc_os, aes(y = lbl)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = meta_lci, xmax = meta_uci, color = sig_flag), orientation = "y", width = 0.25, linewidth = 0.7) +
  geom_point(aes(x = meta_hr, color = sig_flag, shape = "Unadjusted Meta-HR"), size = 3.2) +
  geom_point(aes(x = med_hr_adj_drv, shape = "Driver-mRNA Adjusted HR"), size = 2.8, color = "black") +
  scale_color_manual(values = c("Meta p < 0.05" = "#d73027", "Not Sig (p >= 0.05)" = "#878787")) +
  scale_shape_manual(values = c("Unadjusted Meta-HR" = 16, "Driver-mRNA Adjusted HR" = 4)) +
  scale_x_log10(limits = c(0.45, 5.8)) +
  labs(title = "B. Candidate ncRNA OS Effects & Driver-Mediation Audit",
       subtitle = "Black 'x' = HR after adjusting for Driver mRNA (no attenuation -> NOT driver-mediated!)",
       x = "Hazard Ratio per 1-SD ncRNA Expression (log scale)", y = NULL, color = NULL, shape = NULL) +
  theme_pub(9.5) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# Panel C & D: Clean Kaplan-Meier plots in BeatAML2 (NPM1-mut: NPM1 vs NEAT1; CBFB-MYH11: MYH11 vs HOXA10-AS)
make_km_plot <- function(df_meta, df_expr, subtype_col, gene, title_txt) {
  d <- merge(df_meta[get(subtype_col) == 1, .(sample_id, OS_days, OS_event)],
             df_expr[, c("sample_id", gene), with = FALSE], by = "sample_id")
  d <- d[is.finite(OS_days) & OS_days > 0 & !is.na(OS_event) & is.finite(get(gene))]
  d[, OS_years := OS_days / 365.25]
  d[, grp := ifelse(get(gene) >= median(get(gene)), paste0(gene, " High"), paste0(gene, " Low"))]
  sf <- survfit(Surv(OS_years, OS_event) ~ grp, data = d)
  sd_t <- survdiff(Surv(OS_years, OS_event) ~ grp, data = d)
  p_lr <- 1 - pchisq(sd_t$chisq, df = 1)
  # Extract step data cleanly
  strata_names <- names(sf$strata)
  km_df <- data.frame(
    time = sf$time,
    surv = sf$surv,
    group = rep(gsub("^grp=", "", strata_names), sf$strata)
  )
  # Add time = 0, surv = 1 start points
  starts <- data.frame(time = 0, surv = 1, group = unique(km_df$group))
  km_df <- rbind(starts, km_df)
  ggplot(km_df, aes(x = time, y = surv, color = group)) +
    geom_step(linewidth = 1.0) +
    scale_color_manual(values = c("#d73027", "#2166ac")) +
    scale_y_continuous(limits = c(0, 1.02), labels = scales::percent_format()) +
    labs(title = title_txt,
         subtitle = sprintf("BeatAML2 (n=%d, events=%d) | Log-rank p = %.4g", nrow(d), sum(d$OS_event == 1), p_lr),
         x = "Overall Survival (Years)", y = "Survival Probability", color = NULL) +
    theme_pub(9.5)
}

p4c <- make_km_plot(bm_meta, bm_expr, "NPM1_mut", "NPM1", "C. NPM1-mut: NPM1 (Null)")
p4d <- make_km_plot(bm_meta, bm_expr, "NPM1_mut", "NEAT1", "D. NPM1-mut: NEAT1")
p4e <- make_km_plot(bm_meta, bm_expr, "CBFB_MYH11", "MYH11", "E. CBFB-MYH11: MYH11 (Null)")
p4f <- make_km_plot(bm_meta, bm_expr, "CBFB_MYH11", "HOXA10-AS", "F. CBFB-MYH11: HOXA10-AS")

fig4 <- (p4a | p4b) / (p4c | p4d | p4e | p4f) + plot_layout(heights = c(1.25, 1))
ggsave("results/figures/Fig4_Survival_Forest_and_Mediation.png", fig4, width = 15.5, height = 10.2, dpi = 300)
ggsave("results/figures/Fig4_Survival_Forest_and_Mediation.pdf", fig4, width = 15.5, height = 10.2)

cat("=== ALL 4 PUBLICATION-GRADE FIGURES GENERATED SUCCESSFULLY ===\n")
