suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(survival)
  library(scales)
})

base_dir <- "."
tab_dir  <- file.path(base_dir, "results/tables")
proc_dir <- file.path(base_dir, "data/processed")
fig_dir  <- file.path(base_dir, "results/figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Global Nature/Blood-style theme
theme_pub <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.2, hjust = 0, color = "#111827"),
      plot.subtitle = element_text(size = base_size - 0.8, color = "#4B5563", margin = margin(b = 6)),
      axis.title = element_text(face = "bold", size = base_size - 0.3, color = "#1F2937"),
      axis.text = element_text(size = base_size - 1.0, color = "#374151"),
      legend.title = element_text(face = "bold", size = base_size - 1.0),
      legend.text = element_text(size = base_size - 1.2),
      legend.background = element_rect(fill = NA, color = NA),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.8),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.35),
      plot.margin = margin(8, 10, 8, 8)
    )
}

save_both <- function(plot_obj, stem, w, h) {
  ggsave(file.path(fig_dir, paste0(stem, ".png")), plot_obj, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot_obj, width = w, height = h, device = cairo_pdf, bg = "white")
  cat("Saved:", stem, sprintf("(%.1f x %.1f in)\n", w, h))
}

# ==============================================================================
# FIGURE 1: Six-Layer Confounding Firewall Panorama, PGPI, & F6 Universal Null
# ==============================================================================
fw <- fread(file.path(tab_dir, "13a_all12_drivers_6layer_attrition_master.csv"))
fw[, target_label := paste0(gsub("_mut", "m", gsub("_r", "-r", subtype)), " -> ", driver_gene)]
fw[, target_label := factor(target_label, levels = rev(target_label))]

# Panel A: Six-Layer Attrition Tile/Bar Matrix across all 12 targets
fw_long <- melt(
  fw[, .(target_label,
         `F1: Pseudogenes\n(|rho|>=0.4)` = F1_pseudogenes_r04,
         `F2: Bulk Raw\n(FDR<0.05)` = F2_bulk_raw_FDR05_r25,
         `F3: Cell-State &\nGenomic Adj` = F3_cellstate_genomic_adj,
         `F4: +MYC/Ribo\nMaster Adj` = F4_master_program_adj,
         `F5: SC Within-State\n(Own F4 Surv.)` = F5_sc_survivors_own_F4,
         `F6: Driver OS\n(p<0.05)` = as.integer(F6_driver_OS_p < 0.05))],
  id.vars = "target_label", variable.name = "layer", value.name = "count"
)
fw_long[, log_val := log10(count + 1)]
fw_long[, txt_col := ifelse(log_val > 2.0, "white", "#111827")]

p1a <- ggplot(fw_long, aes(x = layer, y = target_label, fill = log_val)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = comma(count), color = txt_col), size = 3.1, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c("#F8FAFC", "#DBEAFE", "#60A5FA", "#2563EB", "#1E3A8A"),
    name = "log10(Count + 1)"
  ) +
  labs(
    title = "A. Six-Layer Confounding Firewall Across 12 AML Driver Targets",
    subtitle = "From 4,807 pseudogenes & 9,675 bulk raw hits down to 38/454 (8.4%) SC survivors and 0/12 OS-predictive drivers",
    x = NULL, y = NULL
  ) +
  theme_pub(9.5) +
  theme(
    axis.text.x = element_text(size = 8.2, face = "bold", lineheight = 0.95),
    axis.text.y = element_text(size = 8.4, face = "bold"),
    legend.position = "bottom",
    legend.key.width = unit(1.2, "cm"),
    legend.key.height = unit(0.28, "cm"),
    panel.grid.major = element_blank()
  )

# Panel B: Pan-Gene Promiscuity Index (PGPI)
pgpi <- fread(file.path(tab_dir, "11a_ncrna_pangene_promiscuity_audit.csv"))
cat_map <- c(
  "Bulk_Trans_Collapsed_SC" = "Bulk Trans (Collapsed in SC)",
  "SC_Validated_RUNX1" = "SC Validated (t(8;21) Module)",
  "MYC_Ribosome_5TOP" = "5'-TOP / MYC-Ribosome Module",
  "SC_Validated_State_Axis" = "SC State Axis (NEAT1 / MALAT1)",
  "Cis_Locus_Benchmark" = "Cis-Locus Benchmark",
  "Cis_Locus_21q22_RUNX1" = "Cis 21q22 Benchmark (LINC00649)"
)
pgpi[, group_lbl := cat_map[category]]
# Select 22 clearest representative ncRNAs
keep_pg <- c("CKMT2-AS1", "NNT-AS1", "HCG18", "MCM3AP-AS1", "OIP5-AS1", "ENTPD1-AS1", "DHRS4-AS1", "MAST4-AS1",
             "KCNQ1OT1", "FTX", "GAS5", "DANCR", "SNHG8", "ZFAS1", "SNHG6",
             "MIR181A1HG", "HOXA10-AS", "NEAT1", "HOXA-AS3", "MALAT1", "HOTAIRM1", "LINC00649", "HOTTIP", "MEIS1-AS3")
pg_sub <- pgpi[ncRNA %in% keep_pg]
pg_sub[, ncRNA := factor(ncRNA, levels = pg_sub[order(pct_coding_r_ge_04)]$ncRNA)]

pal_pg <- c(
  "Bulk Trans (Collapsed in SC)" = "#DC2626",
  "SC Validated (t(8;21) Module)" = "#D97706",
  "5'-TOP / MYC-Ribosome Module" = "#7C3AED",
  "SC State Axis (NEAT1 / MALAT1)" = "#0D9488",
  "Cis-Locus Benchmark" = "#2563EB",
  "Cis 21q22 Benchmark (LINC00649)" = "#1D4ED8"
)

p1b <- ggplot(pg_sub, aes(x = pct_coding_r_ge_04, y = ncRNA, color = group_lbl)) +
  geom_segment(aes(x = 0, xend = pct_coding_r_ge_04, y = ncRNA, yend = ncRNA), linewidth = 0.75, alpha = 0.75) +
  geom_point(size = 2.7) +
  geom_text(aes(label = sprintf("%.1f%%", pct_coding_r_ge_04)), hjust = -0.25, size = 2.6, color = "#1F2937", show.legend = FALSE) +
  scale_color_manual(values = pal_pg, name = "Functional / Audit Class") +
  scale_x_continuous(limits = c(0, 35), expand = c(0, 0)) +
  labs(
    title = "B. Pan-Gene Promiscuity Index (PGPI)",
    subtitle = "% of 15,886 coding genes with |rho| >= 0.4 in BeatAML2 (n=602)",
    x = "% of Human Coding Genome Correlated (|rho| >= 0.4)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(
    axis.text.y = element_text(size = 7.8, face = "bold"),
    legend.position = c(0.68, 0.25),
    legend.background = element_rect(fill = alpha("white", 0.9), color = "#E5E7EB", linewidth = 0.3),
    legend.key.size = unit(0.35, "cm")
  )

# Panel C: F6 Driver mRNA OS Universal Null Forest Plot across ALL 12 targets
os12 <- fread(file.path(tab_dir, "12b_adult_6cohort_meta_os_summary.csv"))
os_ex <- fread(file.path(tab_dir, "12f_expanded6_driver_os_meta.csv"))
os07 <- fread(file.path(tab_dir, "07b_driver_and_signaling_os_meta.csv"))

f6_list <- list()
for (i in seq_len(nrow(fw))) {
  st <- fw$subtype[i]; dg <- fw$driver_gene[i]
  m <- os12[subtype == st & feature == dg]
  if (nrow(m) == 0) m <- os_ex[subtype == st & driver_gene == dg]
  if (nrow(m) == 0) m <- os07[subtype == st & feature == dg]
  if (nrow(m) > 0) {
    r0 <- m[1]
    lci_v <- if ("lci" %in% names(r0)) r0$lci else r0$meta_lci
    uci_v <- if ("uci" %in% names(r0)) r0$uci else r0$meta_uci
    tn <- if ("total_n" %in% names(r0)) r0$total_n else r0$n_total
    f6_list[[i]] <- data.table(
      label = sprintf("%s -> %s (n=%d)", gsub("_mut", "m", gsub("_r", "-r", st)), dg, tn),
      hr = r0$meta_hr, lci = lci_v, uci = uci_v, p = r0$meta_p
    )
  }
}
f6_dt <- rbindlist(f6_list)
f6_dt[, label := factor(label, levels = rev(label))]

p1c <- ggplot(f6_dt, aes(x = hr, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#DC2626", linewidth = 0.65) +
  geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0.25, color = "#475569", linewidth = 0.65) +
  geom_point(size = 2.8, color = "#1E40AF", fill = "#93C5FD", shape = 21, stroke = 0.8) +
  geom_text(aes(x = uci, label = sprintf("HR=%.2f (p=%.2f)", hr, p)), hjust = -0.08, size = 2.6, color = "#374151") +
  scale_x_log10(limits = c(0.45, 3.6), breaks = c(0.5, 0.75, 1.0, 1.5, 2.0)) +
  labs(
    title = "C. Layer F6: Driver mRNA Level vs OS (0/12 Significant)",
    subtitle = "Adult meta-Cox within each mutated/rearranged subtype (per 1-SD mRNA)",
    x = "Hazard Ratio (95% CI, log scale)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(axis.text.y = element_text(size = 8.0, face = "bold"))

fig1 <- (p1a) / (p1b | p1c) + plot_layout(heights = c(1.05, 1.15))
save_both(fig1, "Fig1_Fused_SixLayer_Firewall_PGPI_and_F6Null", 14.5, 10.8)

# ==============================================================================
# FIGURE 2: Bulk-to-Single-Cell Validation, F4 Program Collapse & Cell-Source
# ==============================================================================
cand <- fread(file.path(tab_dir, "13b_all12_drivers_candidate_master.csv"))
cand_sub <- cand[is_ncrna == TRUE & subtype %in% c("NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1", "KMT2A_r") & n_units >= 5]
cand_sub[, pair_grp := paste0(gsub("_mut", "m", gsub("_r", "-r", subtype)), "->", driver_gene)]
cand_sub[, tier_short := fcase(
  audit_tier == "Tier_A1_SC_Validated_Cis_Band", "Tier A1: Cis-Band SC Validated",
  audit_tier %in% c("Tier_A2_SC_Validated_Same_Chr", "Tier_A2_SC_Validated_Trans_or_State", "Tier_A3_SC_Validated_Broad_Module"), "Tier A2/A3: Trans/State SC Validated",
  audit_tier == "Tier_B_Normal_Immune_Enriched_SC", "Tier B: Normal-Immune Biased",
  audit_tier == "Tier_D_Promiscuous_Bulk_Hitchhiker", "Tier D: Global Promiscuous (PGPI>=15%)",
  default = "Tier C: Collapsed in Single Cells"
)]

# Deduplicate key points to label cleanly
label_specs <- data.table(
  subtype = c("NPM1_mut", "NPM1_mut", "NPM1_mut", "NPM1_mut", "NPM1_mut",
              "RUNX1_RUNX1T1", "RUNX1_RUNX1T1", "RUNX1_RUNX1T1", "RUNX1_RUNX1T1",
              "KMT2A_r", "TP53_mut", "CBFB_MYH11"),
  driver_gene = c("NPM1", "NPM1", "NPM1", "NPM1", "NPM1",
                  "RUNX1T1", "RUNX1T1", "RUNX1T1", "RUNX1T1",
                  "HOXA9", "TP53", "CBFB"),
  gene = c("NEAT1", "GAS5", "SNHG6", "SNHG8", "LINC00649",
           "FTX", "MIR181A1HG", "LINC00649", "PROSER2-AS1",
           "HOXA10-AS", "CKMT2-AS1", "HCG18")
)
cand_sub[, to_label := paste(subtype, driver_gene, gene) %in% paste(label_specs$subtype, label_specs$driver_gene, label_specs$gene)]
cand_sub[, lbl_txt := ifelse(to_label, paste0(gene, " (", gsub("_mut", "m", gsub("_r", "-r", subtype)), ")"), "")]

pal_tier <- c(
  "Tier A1: Cis-Band SC Validated" = "#1D4ED8",
  "Tier A2/A3: Trans/State SC Validated" = "#0D9488",
  "Tier B: Normal-Immune Biased" = "#9333EA",
  "Tier D: Global Promiscuous (PGPI>=15%)" = "#DC2626",
  "Tier C: Collapsed in Single Cells" = "#9CA3AF"
)

p2a <- ggplot(cand_sub, aes(x = meta_rho_raw, y = median_rho_metacell, color = tier_short)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_point(aes(size = ifelse(to_label, 2.8, 1.5), alpha = ifelse(to_label, 0.95, 0.55))) +
  scale_size_identity() + scale_alpha_identity() +
  geom_text_repel(
    data = cand_sub[to_label == TRUE],
    aes(label = lbl_txt), size = 2.8, fontface = "bold", color = "#111827", max.overlaps = 20,
    box.padding = 0.45, point.padding = 0.25, segment.color = "#4B5563", show.legend = FALSE
  ) +
  scale_color_manual(values = pal_tier, name = "Audit Tier") +
  labs(
    title = "A. Bulk Meta-Correlation vs Single-Cell Malignant Within-State Metacells",
    subtitle = "306,230 malignant AML blasts across 9 scRNA-seq cohorts (Zeng 2025); most bulk hits collapse near r = 0",
    x = "Bulk Cross-Cohort Meta-Spearman rho (Raw)",
    y = "Single-Cell Within-Patient Within-State Median rho"
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", legend.text = element_text(size = 7.6)) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE))

# Panel B: Layer F4 Master-Program Co-Regulation Collapse in NPM1-mut
b_npm <- fread(file.path(tab_dir, "09_bulk_6layer_NPM1_mut_NPM1.csv"))
npm_genes <- c("GAS5", "ZFAS1", "SNHG8", "SNHG6", "SNHG1", "SNHG3", "DANCR", "KTN1-AS1", "NEAT1", "LINC00649")
npm_sub <- b_npm[ncRNA %in% npm_genes, .(gene = ncRNA, Raw = meta_rho_raw, `F3: Cell-State Adj` = meta_rho_adj3, `F4: +MYC/Ribo Adj` = meta_rho_adj4_master)]
npm_sub <- npm_sub[!duplicated(gene)]
npm_sub[, gene := factor(gene, levels = npm_sub[order(Raw)]$gene)]
npm_long <- melt(npm_sub, id.vars = "gene", variable.name = "step", value.name = "rho")
npm_long[, step := factor(step, levels = c("Raw", "F3: Cell-State Adj", "F4: +MYC/Ribo Adj"))]

p2b <- ggplot(npm_long, aes(x = rho, y = gene, color = step, group = gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_line(color = "#CBD5E1", linewidth = 1.1) +
  geom_point(size = 3.2) +
  scale_color_manual(values = c("Raw" = "#DC2626", "F3: Cell-State Adj" = "#F59E0B", "F4: +MYC/Ribo Adj" = "#1D4ED8"), name = "Adjustment Layer") +
  labs(
    title = "B. Layer F4: MYC/Ribosome Collapse in NPM1-mut",
    subtitle = "Adjusting for MYC & Ribosome collapses DANCR/SNHGs & halves GAS5/ZFAS1",
    x = "Correlation with NPM1 mRNA (Meta-rho)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "bold"))

# Panel C: Single-Cell Cell-Source Deconvolution (Malignant vs Normal Immune)
sc_src <- rbind(
  fread(file.path(tab_dir, "10a_sc_expanded_malig_vs_norm.csv")),
  fread(file.path(tab_dir, "06a_sc_malig_vs_normal_source.csv")),
  fill = TRUE
)
sc_src <- sc_src[!duplicated(paste(subtype, gene))]
src_picks <- data.table(
  subtype = c("NPM1_mut", "RUNX1_RUNX1T1", "TP53_mut", "NPM1_mut", "NPM1_mut", "RUNX1_RUNX1T1", "RUNX1_RUNX1T1", "KMT2A_r", "NPM1_mut", "FLT3_ITD"),
  gene    = c("LINC00649", "LINC00649", "LINC-PINT", "NEAT1", "GAS5", "FTX", "MIR181A1HG", "HOXA10-AS", "HOXA9", "CD3D"),
  lbl     = c("LINC00649 (NPM1m: 3.8x Normal)", "LINC00649 (t(8;21): Malignant!)", "LINC-PINT (TP53m: 3.1x Normal)",
              "NEAT1 (NPM1m)", "GAS5 (NPM1m)", "FTX (t(8;21))", "MIR181A1HG (t(8;21))",
              "HOXA10-AS (KMT2A-r)", "HOXA9 (NPM1m Anchor)", "CD3D (Normal T-cell Control)")
)
src_df <- merge(src_picks, sc_src, by = c("subtype", "gene"), all.x = TRUE)
src_df <- src_df[!is.na(log2fc_malig_vs_norm)]
src_df[, dir_cls := ifelse(log2fc_malig_vs_norm < -0.8, "Normal Immune-Biased (Artifact)",
                           ifelse(log2fc_malig_vs_norm > 0.5, "Malignant Blast-Enriched", "Balanced (Both Compartments)"))]
src_df[, lbl := factor(lbl, levels = src_df[order(log2fc_malig_vs_norm)]$lbl)]

p2c <- ggplot(src_df, aes(x = log2fc_malig_vs_norm, y = lbl, fill = dir_cls)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sprintf("%+.2f", log2fc_malig_vs_norm),
                hjust = ifelse(log2fc_malig_vs_norm >= 0, -0.15, 1.15)),
            size = 2.8, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c(
    "Normal Immune-Biased (Artifact)" = "#DC2626",
    "Balanced (Both Compartments)" = "#64748B",
    "Malignant Blast-Enriched" = "#0D9488"
  ), name = "Cell Source") +
  scale_x_continuous(limits = c(-8.2, 4.8)) +
  labs(
    title = "C. Single-Cell Compartment Source (Malignant vs Normal Immune)",
    subtitle = "LINC00649 is 3.8x normal-immune biased in NPM1m yet malignant-enriched in t(8;21)",
    x = "log2 Fold-Change (Malignant Blasts / Normal Immune CPM)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.0, face = "bold")) +
  guides(fill = guide_legend(nrow = 2))

fig2 <- (p2a | (p2b / p2c)) + plot_layout(widths = c(1.18, 1.0))
save_both(fig2, "Fig2_Fused_Bulk_vs_SC_F4Collapse_and_CellSource", 15.0, 9.5)

# ==============================================================================
# FIGURE 3: Bidirectional Causal Perturbation Validation Benchmark (7 GEO Studies)
# ==============================================================================
pert <- fread(file.path(tab_dir, "14_causal_perturbation_benchmark.csv"))

# Panel A: Reverse Causality - NPM1c Acute dTAG (3h vs 24h) & Selinexor 6h (GSE196477)
g3a_genes <- c("HOXA11", "HOXA13", "HOXA9", "HOXA10", "HOXA10-AS", "HOTTIP", "MEIS1",
               "GAS5", "SNHG8", "CDKN1A", "BCL2", "NEAT1", "CD14", "LYZ")
p3a_df <- pert[study == "GSE196477" & gene %in% g3a_genes]
# Ensure 0 for missing (not in DEG list) so 3h vs 24h comparison is transparent
grid3a <- CJ(contrast = c("OCIAML3_NPM1c_dTAG_3h", "OCIAML3_NPM1c_dTAG_24h", "OCIAML3_Selinexor_6h"), gene = g3a_genes)
p3a_df <- merge(grid3a, p3a_df[, .(contrast, gene, log2FC, padj)], by = c("contrast", "gene"), all.x = TRUE)
p3a_df[is.na(log2FC), `:=`(log2FC = 0, padj = 1)]
p3a_df[, contrast_lbl := factor(contrast,
  levels = c("OCIAML3_NPM1c_dTAG_3h", "OCIAML3_Selinexor_6h", "OCIAML3_NPM1c_dTAG_24h"),
  labels = c("NPM1c dTAG (3h: Direct)", "Selinexor (6h: Nuclear Export)", "NPM1c dTAG (24h: Differentiation)")
)]
p3a_df[, gene := factor(gene, levels = g3a_genes)]
p3a_df[, sig_star := ifelse(!is.na(padj) & padj < 0.001, "***", ifelse(!is.na(padj) & padj < 0.05, "*", ""))]

p3a <- ggplot(p3a_df, aes(x = gene, y = log2FC, fill = contrast_lbl)) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_vline(xintercept = 7.5, linetype = "dashed", color = "#9CA3AF", linewidth = 0.6) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_text(aes(label = sig_star, y = ifelse(log2FC >= 0, log2FC + 0.12, log2FC - 0.18)),
            position = position_dodge(width = 0.78), size = 2.8, fontface = "bold", color = "#111827") +
  annotate("text", x = 4.0, y = 1.75, label = "Immediate Direct Cis-HOXA Shutdown (3h)", size = 2.9, fontface = "bold", color = "#1D4ED8") +
  annotate("text", x = 11.2, y = 1.75, label = "Delayed Differentiation Surge (24h)\nNEAT1 + BCL2 + CD14 + LYZ", size = 2.8, fontface = "bold", color = "#0F766E") +
  scale_fill_manual(values = c("#1D4ED8", "#60A5FA", "#0D9488"), name = "Condition") +
  labs(
    title = "A. Reverse Causality: Acute NPM1c Degradation (GSE196477)",
    subtitle = "3h collapses cis HOXA10-AS/HOTTIP; 24h co-induces NEAT1 (+0.62) & BCL2 (+0.58)",
    x = NULL, y = "log2 Fold-Change vs Vehicle"
  ) +
  theme_pub(9.5) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 8.4),
        legend.position = "bottom")

# Panel B: Reverse Causality - RUNX1-RUNX1T1 Acute dTAG Time-Course (GSE153264)
tmap <- c("Kasumi1_dTAG_2h_vs_0h" = 2, "Kasumi1_dTAG_4h_vs_0h" = 4, "Kasumi1_dTAG_8h_vs_0h" = 8, "Kasumi1_dTAG_24h_vs_0h" = 24)
p3b_df <- pert[study == "GSE153264" & contrast %in% names(tmap) & gene %in% c("MYC", "PROSER2-AS1", "NEAT1", "FTX", "ENTPD1-AS1", "RUNX1")]
p3b_df[, hours := tmap[contrast]]
p3b_zero <- data.table(gene = unique(p3b_df$gene), hours = 0, log2FC = 0, padj = 1)
p3b_plot <- rbind(p3b_zero, p3b_df[, .(gene, hours, log2FC, padj)])
p3b_plot[, gtype := fcase(
  gene == "PROSER2-AS1", "PROSER2-AS1 (Bulk #1 -> Reverse Target!)",
  gene == "MYC", "MYC (Direct AE Target Control)",
  gene == "NEAT1", "NEAT1 (24h Late Shift)",
  gene == "FTX", "FTX (SC Tier-A, Unchanged)",
  gene == "ENTPD1-AS1", "ENTPD1-AS1 (SC Tier-A, Unchanged)",
  gene == "RUNX1", "RUNX1 mRNA (Unchanged)"
)]
pal_3b <- c(
  "PROSER2-AS1 (Bulk #1 -> Reverse Target!)" = "#DC2626",
  "MYC (Direct AE Target Control)" = "#1D4ED8",
  "NEAT1 (24h Late Shift)" = "#0D9488",
  "FTX (SC Tier-A, Unchanged)" = "#D97706",
  "ENTPD1-AS1 (SC Tier-A, Unchanged)" = "#9333EA",
  "RUNX1 mRNA (Unchanged)" = "#64748B"
)

p3b <- ggplot(p3b_plot, aes(x = hours, y = log2FC, color = gtype, group = gtype)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_line(linewidth = 1.05) +
  geom_point(aes(shape = ifelse(padj < 0.05, "q < 0.05", "NS")), size = 2.8) +
  scale_shape_manual(values = c("q < 0.05" = 16, "NS" = 1), name = "Cuffdiff Significance") +
  scale_color_manual(values = pal_3b, name = "Gene") +
  scale_x_continuous(breaks = c(0, 2, 4, 8, 24)) +
  labs(
    title = "B. Reverse Causality: RUNX1-RUNX1T1 dTAG (GSE153264)",
    subtitle = "Bulk #1 PROSER2-AS1 drops at 4h (-0.60, q=0.006) & 24h (-0.70)",
    x = "Hours After Acute RUNX1-RUNX1T1 Degradation (Kasumi-1)", y = "log2 Fold-Change vs 0h"
  ) +
  theme_pub(9.5) +
  theme(legend.position = "right", legend.key.size = unit(0.4, "cm"))

# Panel C: Forward Causality - Cis Positive Control (HOTTIP KO/VP160), Trans Nulls (NEAT1 ASO, GAS5 siRNA), & Primary HSPC HOXA10-AS OE (GSE123694)
hoxa_oe <- fread(file.path(tab_dir, "21_gse123694_hoxa10as_hspc_oe_benchmark.csv"))
fwd_rows <- rbindlist(list(
  pert[study == "GSE114981" & contrast == "MOLM13_HOTTIP_KO_vs_WT" & gene %in% c("HOTTIP", "HOXA11", "HOXA13", "NPM1", "CBFB"),
       .(exp = "HOTTIP KO\n(MOLM13 Cis Ctrl)", gene, log2FC, p = pvalue,
         role = ifelse(gene == "HOTTIP", "Perturbed ncRNA", ifelse(gene %in% c("HOXA11", "HOXA13"), "Cis Target mRNA", "Trans Driver mRNA")))],
  pert[study == "GSE114981" & contrast == "MOLM13_HOTTIP_VP160_vs_WT" & gene %in% c("HOXA11", "HOXA13", "NPM1", "CBFB"),
       .(exp = "HOTTIP-VP160\n(MOLM13 Cis Act.)", gene, log2FC, p = pvalue,
         role = ifelse(gene %in% c("HOXA11", "HOXA13"), "Cis Target mRNA", "Trans Driver mRNA"))],
  pert[study == "GSE309556" & gene %in% c("NEAT1", "NPM1", "MYC", "BCL2", "MCL1", "TP53"),
       .(exp = "NEAT1 Gapmer ASO\n(70% KD, Trans)", gene, log2FC, p = pvalue,
         role = ifelse(gene == "NEAT1", "Perturbed ncRNA", "Trans Driver mRNA"))],
  pert[study == "GSE129624" & gene %in% c("NPM1", "MYC", "TP53", "CBFB"),
       .(exp = "GAS5 siRNA KD\n(5'-TOP Trans)", gene, log2FC, p = padj,
         role = "Trans Driver mRNA")],
  hoxa_oe[gene %in% c("CBFB", "MYH11", "NPM1", "BIRC3", "RELB", "CCNB2", "SPDL1", "CENPE"),
          .(exp = "HOXA10-AS OE\n(CD34+ HSPC, GSE123694)", gene, log2FC, p = p_val,
            role = ifelse(gene %in% c("CBFB", "MYH11", "NPM1"), "Trans Driver mRNA", "NF-kB / Mitotic Program"))]
))
fwd_rows[, exp := factor(exp, levels = c("HOTTIP KO\n(MOLM13 Cis Ctrl)", "HOTTIP-VP160\n(MOLM13 Cis Act.)",
                                         "NEAT1 Gapmer ASO\n(70% KD, Trans)", "GAS5 siRNA KD\n(5'-TOP Trans)",
                                         "HOXA10-AS OE\n(CD34+ HSPC, GSE123694)"))]
fwd_rows[, sig_lbl := ifelse(!is.na(p) & p < 0.01, "**", ifelse(!is.na(p) & p < 0.05, "*", "NS"))]

p3c <- ggplot(fwd_rows, aes(x = gene, y = log2FC, fill = role)) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sprintf("%+.2f\n(%s)", log2FC, sig_lbl),
                y = ifelse(log2FC >= 0, log2FC + 0.38, log2FC - 0.42)),
            size = 2.2, fontface = "bold", lineheight = 0.85) +
  facet_grid(~ exp, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(
    "Perturbed ncRNA" = "#64748B",
    "Cis Target mRNA" = "#1D4ED8",
    "Trans Driver mRNA" = "#DC2626",
    "NF-kB / Mitotic Program" = "#0D9488"
  ), name = "Gene Role") +
  scale_y_continuous(limits = c(-3.4, 3.5)) +
  labs(
    title = "C. Forward Causality (5 Studies): Cis HOTTIP Shifts HOXA11/13; NEAT1/GAS5/HOXA10-AS Leave Drivers Unchanged",
    subtitle = "Primary CD34+ HSPC HOXA10-AS OE leaves CBFB/MYH11/NPM1 null while inducing BIRC3/RELB & repressing mitotic CCNB2/SPDL1/CENPE",
    x = NULL, y = "log2 Fold-Change (Perturbed / Control)"
  ) +
  theme_pub(9.5) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 7.8),
        strip.text = element_text(size = 8.0, face = "bold"),
        legend.position = "bottom")

fig3 <- (p3a | p3b) / p3c + plot_layout(heights = c(1.05, 1.05))
save_both(fig3, "Fig3_Fused_Bidirectional_Causal_Perturbation_Benchmark", 15.8, 10.6)

# ==============================================================================
# FIGURE 4: Route B Deep Dive 1 — NPM1 NEAT1/Nucleolar Axis & VEN-HMA Reversal
# ==============================================================================
# Panel A: SC NPM1-mut Differentiation Trajectory (NEAT1 vs NPM1/GAS5)
npm_sc <- fread(file.path(tab_dir, "10d_sc_npm1_neat1_state_dissection.csv"))
st_ord_npm <- c("HSC_MPP", "LMPP", "GMP", "ProMono", "Monocyte")
npm_traj <- npm_sc[diff_state %in% st_ord_npm & n_cells >= 20,
                   .(NEAT1 = weighted.mean(mean_NEAT1, n_cells, na.rm = TRUE),
                     NPM1  = weighted.mean(mean_NPM1, n_cells, na.rm = TRUE),
                     GAS5  = weighted.mean(mean_GAS5, n_cells, na.rm = TRUE),
                     LSPC_Cycle = weighted.mean(mean_LSPC_Cycle, n_cells, na.rm = TRUE)),
                   by = diff_state]
npm_traj[, diff_state := factor(diff_state, levels = st_ord_npm)]
npm_traj_l <- melt(npm_traj[, .(diff_state, NEAT1, NPM1, GAS5)], id.vars = "diff_state", variable.name = "gene", value.name = "expr")

npm_traj_l[, v_off := ifelse(diff_state == "LMPP" & gene == "NPM1", 1.25,
                      ifelse(diff_state == "LMPP" & gene == "GAS5", 2.15,
                      ifelse(diff_state == "GMP" & gene == "NEAT1", 1.75, -0.85)))]

p4a <- ggplot(npm_traj_l, aes(x = diff_state, y = expr, color = gene, group = gene)) +
  geom_line(linewidth = 1.25) +
  geom_point(size = 3.2) +
  geom_text(aes(label = sprintf("%.2f", expr), vjust = v_off), size = 2.7, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("NEAT1" = "#0D9488", "NPM1" = "#DC2626", "GAS5" = "#7C3AED"), name = "Gene") +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.16))) +
  labs(
    title = "A. NPM1-mut Single-Cell State Axis (43 pts, 122,032 Blasts)",
    subtitle = "NEAT1 surges along differentiation (2.07->3.62) while NPM1 & GAS5 crash",
    x = "Malignant Differentiation State (BoneMarrowMap)", y = "Mean Normalized Expression (log1p CP10K)"
  ) +
  theme_pub(9.5) +
  theme(legend.position = c(0.16, 0.22),
        legend.background = element_rect(fill = alpha("white", 0.9), color = "#E5E7EB"))

# Panel B: BeatAML2 NPM1-mut Ex Vivo Venetoclax Confounding Collapse
ven_conf <- fread(file.path(tab_dir, "11e_npm1_venetoclax_state_confounding.csv"))
vc_picks <- c("SIG_Myeloid_Mature", "GAS5", "NPM1", "SNHG6", "ZFAS1", "SNHG8", "NEAT1", "BCL2", "MCL1")
vc_sub <- ven_conf[gene %in% vc_picks]
vc_plot <- rbind(
  vc_sub[, .(feature = gene, mode = "Unadjusted (Venetoclax AUC)", rho = rho_ven_raw, p_lbl = "")],
  vc_sub[!is.na(rho_ven_adj_state), .(feature = gene, mode = "Adjusted for Monocytic State", rho = rho_ven_adj_state,
             p_lbl = ifelse(p_adj_state < 0.05, sprintf("p=%.3f*", p_adj_state), sprintf("p=%.2f", p_adj_state)))]
)
vc_ord <- vc_sub[order(rho_ven_raw)]$gene
vc_plot[, feature := factor(feature, levels = vc_ord)]

p4b <- ggplot(vc_plot, aes(x = rho, y = feature, fill = mode)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65) +
  geom_text(data = vc_plot[mode == "Adjusted for Monocytic State" & p_lbl != ""],
            aes(label = p_lbl, x = ifelse(rho >= 0, rho + 0.03, rho - 0.03),
                hjust = ifelse(rho >= 0, 0, 1)),
            size = 2.6, fontface = "bold", color = "#1D4ED8", position = position_dodge(width = 0.72)) +
  scale_fill_manual(values = c("Unadjusted (Venetoclax AUC)" = "#CBD5E1", "Adjusted for Monocytic State" = "#1D4ED8"), name = NULL) +
  scale_x_continuous(limits = c(-0.85, 0.98)) +
  labs(
    title = "B. BeatAML2 NPM1-mut Ex Vivo Venetoclax Confounding (n=95)",
    subtitle = "GAS5/NPM1/SNHGs evaporate upon monocytic adjustment; only direct target BCL2 survives (p=0.027)",
    x = "Spearman Correlation with Venetoclax Resistance (AUC; <0 = Sensitive)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "bold"))

# Panel C: Finland_VENHMA Real-World Clinical OS KM Curve (NEAT1 High vs Low)
fin <- fread(file.path(proc_dir, "finland_venhma_full_clinical_merged.csv"))
fin[, os_event := ifelse(status == "Dead", 1L, 0L)]
med_neat <- median(fin$NEAT1, na.rm = TRUE)
fin[, neat_grp := ifelse(NEAT1 >= med_neat, "NEAT1-High (n=37)", "NEAT1-Low (n=37)")]
fit_km_fin <- survfit(Surv(OS_time_months, os_event) ~ neat_grp, data = fin)
sd_fin <- survdiff(Surv(OS_time_months, os_event) ~ neat_grp, data = fin)
p_lr_fin <- 1 - pchisq(sd_fin$chisq, df = 1)

# Extract clean KM curve dataframe (manual step plot for full ggplot2+patchwork control)
km_to_df <- function(fit) {
  out <- list()
  strata_names <- names(fit$strata)
  idx <- 1
  for (i in seq_along(strata_names)) {
    k <- fit$strata[i]
    sl <- idx:(idx + k - 1)
    idx <- idx + k
    lbl <- sub("^[^=]+=", "", strata_names[i])
    d <- data.table(time = c(0, fit$time[sl]), surv = c(1, fit$surv[sl]),
                    lower = c(1, fit$lower[sl]), upper = c(1, fit$upper[sl]),
                    n.censor = c(0, fit$n.censor[sl]), group = lbl)
    out[[i]] <- d
  }
  rbindlist(out)
}
km_fin_df <- km_to_df(fit_km_fin)

p4c <- ggplot(km_fin_df, aes(x = time, y = surv, color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA, stat = "identity") +
  geom_step(linewidth = 1.2) +
  geom_point(data = km_fin_df[n.censor > 0], shape = 3, size = 2.0, stroke = 0.8) +
  scale_color_manual(values = c("NEAT1-High (n=37)" = "#0D9488", "NEAT1-Low (n=37)" = "#DC2626"), name = NULL) +
  scale_fill_manual(values = c("NEAT1-High (n=37)" = "#0D9488", "NEAT1-Low (n=37)" = "#DC2626"), name = NULL) +
  annotate("text", x = 22, y = 0.86, hjust = 0, size = 3.0, fontface = "bold", color = "#111827",
           label = sprintf("Real-World VEN+HMA (n=74)\nLog-rank p = %.2e\nCont. Cox HR = 0.48 (p = 4.8e-6)\nResponse AUC = 0.742 (p = 0.0045)", p_lr_fin)) +
  scale_y_continuous(limits = c(0, 1.02), labels = percent_format(accuracy = 1)) +
  labs(
    title = "C. Real-World Clinical VEN+HMA OS (Finland Cohort)",
    subtitle = "NEAT1-high predicts dramatically superior clinical survival & CR/CRh response",
    x = "Overall Survival (Months)", y = "Survival Probability"
  ) +
  theme_pub(9.5) +
  theme(legend.position = c(0.24, 0.16),
        legend.background = element_rect(fill = alpha("white", 0.88), color = "#E5E7EB"))

# Panel D: Therapy-Context Reversal & Formal Interaction Forest Plot (Pan-AML + BeatAML2 VEN + 16-Model Finland Audit)
mv_fin <- fread(file.path(tab_dir, "12d_finland_venhma_multivariate_audit.csv"))
os07d <- fread(file.path(tab_dir, "07d_ncrna_os_meta.csv"))
os20a <- fread(file.path(tab_dir, "20a_pan_aml_neat1_per_cohort_and_meta_os.csv"))
os20b <- fread(file.path(tab_dir, "20b_pan_aml_neat1_therapy_interaction.csv"))

chemo_3c_npm1 <- os07d[subtype == "NPM1_mut" & ncRNA == "NEAT1"]
pan_chemo3 <- os20a[analysis == "Meta_PanAML_Chemo_3RNAseq" & feature == "NEAT1_z"]
pan_hma <- os20a[cohort == "BeatAML2_HMA_Mono" & feature == "NEAT1_z"]
bm_ven <- os20a[cohort == "BeatAML2_AnyVEN" & feature == "NEAT1_z"]
int_pan <- os20b[model == "PanAML_3RNAseq_Chemo_vs_FinlandVENHMA" & feature == "NEAT1_z"]
int_pool <- os20b[model == "PanAML_3RNAseq_Chemo_vs_Pooled2Cohort_VENHMA" & feature == "NEAT1_z"]

pick_mv <- c("M0_Univariate_All", "M5_Full_Tech_Plus_Genomics",
             "M6_Full_Tech_Genomics_BCL2_MCL1_Mono_NPM1", "Strat_IDH2_WT_Adj_Batch_TP53",
             "Strat_IDH2_mut_only", "Strat_NPM1_mut_only", "Strat_Treated_Only_FullAdj")
lbl_mv <- c(
  "M0_Univariate_All" = "Finland VEN+HMA: Univariate All (n=74)",
  "M5_Full_Tech_Plus_Genomics" = "Finland VEN+HMA: +Batch/Sort/IDH2/TP53/NPM1",
  "M6_Full_Tech_Genomics_BCL2_MCL1_Mono_NPM1" = "Finland VEN+HMA: +BCL2/MCL1/Mono/NPM1 mRNA",
  "Strat_IDH2_WT_Adj_Batch_TP53" = "Finland VEN+HMA: IDH2-WT Only (n=49, Adj)",
  "Strat_IDH2_mut_only" = "Finland VEN+HMA: IDH2-mut Only (n=25)",
  "Strat_NPM1_mut_only" = "Finland VEN+HMA: NPM1-mut Only (n=15)",
  "Strat_Treated_Only_FullAdj" = "Finland VEN+HMA: Treated Only (n=68, Full Adj)"
)
d4_rows <- rbindlist(list(
  data.table(label = "Chemo-Era: NPM1m 3 RNA-seq Cohorts (n=270)", regime = "Chemo / HMA-Mono",
             hr = chemo_3c_npm1$meta_hr[1], lci = chemo_3c_npm1$meta_lci[1], uci = chemo_3c_npm1$meta_uci[1], p = chemo_3c_npm1$meta_p[1]),
  data.table(label = "Chemo-Era: Pan-AML 3 RNA-seq (n=933)", regime = "Chemo / HMA-Mono",
             hr = pan_chemo3$HR[1], lci = pan_chemo3$CI_low[1], uci = pan_chemo3$CI_high[1], p = pan_chemo3$p[1]),
  data.table(label = "HMA Monotherapy: BeatAML2 No-VEN (n=76)", regime = "Chemo / HMA-Mono",
             hr = pan_hma$HR[1], lci = pan_hma$CI_low[1], uci = pan_hma$CI_high[1], p = pan_hma$p[1]),
  data.table(label = "BeatAML2 Real-World VEN Subset (n=23)", regime = "Venetoclax + HMA",
             hr = bm_ven$HR[1], lci = bm_ven$CI_low[1], uci = bm_ven$CI_high[1], p = bm_ven$p[1]),
  mv_fin[model %in% pick_mv, .(label = lbl_mv[model], regime = "Venetoclax + HMA",
                               hr = hr_or_or, lci = lci, uci = uci, p = p)],
  data.table(label = "Formal Interaction: NEAT1 x VEN+HMA (n=1,007)", regime = "Interaction Term",
             hr = int_pan$HR_interaction[1], lci = int_pan$CI_low_int[1], uci = int_pan$CI_high_int[1], p = int_pan$p_interaction_lrt[1])
))
d4_rows[, label := factor(label, levels = rev(label))]

p4d <- ggplot(d4_rows, aes(x = hr, y = label, color = regime)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#374151", linewidth = 0.6) +
  geom_hline(yintercept = 9.5, linetype = "dotted", color = "#9CA3AF", linewidth = 0.7) +
  geom_hline(yintercept = 1.5, linetype = "dotted", color = "#9CA3AF", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0.25, linewidth = 0.75) +
  geom_point(size = 2.9) +
  geom_text(aes(x = 1.62, label = sprintf("HR=%.2f (p=%.1e)", hr, p)), hjust = 0, size = 2.45, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("Chemo / HMA-Mono" = "#DC2626", "Venetoclax + HMA" = "#0D9488", "Interaction Term" = "#1D4ED8"), name = "Therapy Context") +
  scale_x_log10(limits = c(0.08, 6.5), breaks = c(0.1, 0.25, 0.5, 1.0, 1.5)) +
  labs(
    title = "D. Formal NEAT1 x Therapy Reversal & Confounder Audit",
    subtitle = "Pan-AML NEAT1 x VEN+HMA LRT p=9.8e-7 (Adj p=2.2e-5); HMA-mono null (HR=1.05)",
    x = "OS Hazard Ratio per 1-SD NEAT1 (95% CI, log scale)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.6, face = "bold"))

fig4 <- (p4a | p4b) / (p4c | p4d) + plot_layout(heights = c(0.92, 1.22))
save_both(fig4, "Fig4_Fused_NPM1_NEAT1_Axis_and_VENHMA_Reversal", 15.6, 11.2)

# ==============================================================================
# FIGURE 5: Route B Deep Dive 2 — CBF-AML (CBFB-MYH11 HOXA10-AS & t(8;21) SC)
# ==============================================================================
# Panel A: 6-Cohort Adult CBF-AML Meta-OS Forest Plot
os12b <- fread(file.path(tab_dir, "12b_adult_6cohort_meta_os_summary.csv"))
cbf_os <- os12b[subtype %in% c("CBFB_MYH11", "RUNX1_RUNX1T1") &
                feature %in% c("HOXA10-AS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "FGD5-AS1", "HOXA9", "PROGENy_TGFb", "CBFB", "MYH11",
                               "HOTTIP", "NEAT1", "FTX", "RUNX1T1", "RUNX1", "GAS5")]
cbf_os <- cbf_os[(subtype == "CBFB_MYH11" & feature %in% c("HOXA10-AS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "FGD5-AS1", "HOXA9", "PROGENy_TGFb", "CBFB", "MYH11")) |
                 (subtype == "RUNX1_RUNX1T1" & feature %in% c("HOTTIP", "NEAT1", "FTX", "RUNX1T1", "RUNX1", "GAS5"))]
cbf_os[, clean_f := gsub("HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PI3K-AKT-mTOR", gsub("PROGENy_", "", feature))]
cbf_os[, lbl := sprintf("%s | %s (n=%d)", ifelse(subtype == "CBFB_MYH11", "inv(16)", "t(8;21)"), clean_f, total_n)]
cbf_os[, is_driver := feature %in% c("CBFB", "MYH11", "RUNX1T1", "RUNX1")]
cbf_os[, sig_grp := ifelse(is_driver, "Fusion Driver mRNA (Null)",
                           ifelse(meta_p < 0.001, "FDR < 0.001 Replicated (HOXA10-AS)",
                                  ifelse(meta_p < 0.05, "Meta p < 0.05", "NS (p >= 0.05)")))]
cbf_os <- cbf_os[order(subtype, -meta_hr)]
cbf_os[, lbl := factor(lbl, levels = rev(lbl))]

p5a <- ggplot(cbf_os, aes(x = meta_hr, y = lbl, color = sig_grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#374151", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0.25, linewidth = 0.72) +
  geom_point(size = 3.0) +
  geom_text(aes(x = uci, label = sprintf("HR=%.2f (p=%.3g)", meta_hr, meta_p)), hjust = -0.06, size = 2.55, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c(
    "FDR < 0.001 Replicated (HOXA10-AS)" = "#DC2626",
    "Meta p < 0.05" = "#D97706",
    "Fusion Driver mRNA (Null)" = "#1D4ED8",
    "NS (p >= 0.05)" = "#9CA3AF"
  ), name = NULL) +
  scale_x_log10(limits = c(0.42, 5.2), breaks = c(0.5, 1.0, 1.5, 2.0, 3.0)) +
  labs(
    title = "A. Adult 6-Cohort CBF-AML Meta-OS Forest Plot",
    subtitle = "HOXA10-AS drives inv(16) OS (meta HR=1.96; 4-cohort pooled HR=2.03, p=3.5e-6)",
    x = "OS Hazard Ratio per 1-SD (95% CI, log scale)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.0, face = "bold")) +
  guides(color = guide_legend(nrow = 2))

# Panel B: Replicated CBFB-MYH11 HOXA10-AS KM Curves (BeatAML2 n=40 & GSE6891 n=33)
cbf_bm <- fread(file.path(proc_dir, "beataml2_cbfb_myh11_clinical.csv"))
cbf_bm <- cbf_bm[!is.na(OS_days) & OS_days > 0 & !is.na(OS_event)]
cbf_bm[, `:=`(os_yr = OS_days / 365.25,
              grp = ifelse(`HOXA10-AS` > quantile(`HOXA10-AS`, 0.67, na.rm = TRUE), "HOXA10-AS High (Top 1/3)", "HOXA10-AS Low/Int"))]

mic <- fread(file.path(proc_dir, "adult_microarray_cbf_npm1_survival.csv"))
cbf_g6 <- mic[cohort == "GSE6891" & as.logical(CBFB_MYH11) == TRUE & !is.na(OS_days) & OS_days > 0 & !is.na(OS_event)]
g6_cut <- max(min(cbf_g6$`HOXA10-AS`, na.rm = TRUE) + 0.01, quantile(cbf_g6$`HOXA10-AS`, 0.67, na.rm = TRUE))
cbf_g6[, `:=`(os_yr = OS_days / 365.25,
              grp = ifelse(`HOXA10-AS` >= g6_cut, "HOXA10-AS High (Top 1/3)", "HOXA10-AS Low/Int"))]

km_bm <- km_to_df(survfit(Surv(os_yr, OS_event) ~ grp, data = cbf_bm)); km_bm[, cohort := "BeatAML2 inv(16) (n=40)\nCont. HR=2.28, p=0.0010\nFull-Adj HR=3.05, p=0.0012"]
km_g6 <- km_to_df(survfit(Surv(os_yr, OS_event) ~ grp, data = cbf_g6)); km_g6[, cohort := "GSE6891 inv(16) (n=33)\nCont. HR=1.77, p=0.0069\nAdj-HOXA9 HR=1.75, p=0.0081"]
km_cbf <- rbind(km_bm, km_g6)

p5b <- ggplot(km_cbf, aes(x = time, y = surv, color = group)) +
  geom_step(linewidth = 1.15) +
  geom_point(data = km_cbf[n.censor > 0], shape = 3, size = 1.8) +
  facet_wrap(~ cohort, scales = "free_x") +
  scale_color_manual(values = c("HOXA10-AS High (Top 1/3)" = "#DC2626", "HOXA10-AS Low/Int" = "#1D4ED8"), name = NULL) +
  scale_y_continuous(limits = c(0, 1.02), labels = percent_format(accuracy = 1)) +
  labs(
    title = "B. Independent Adult Replication: CBFB-MYH11 HOXA10-AS OS",
    subtitle = "Top tertile HOXA10-AS identifies an adverse inv(16) subgroup independent of Age/KIT/HOXA9",
    x = "Overall Survival (Years)", y = "Survival Probability"
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", strip.text = element_text(size = 8.0, lineheight = 1.05))

# Panel C: CBFB-MYH11 HOXA10-AS Multi-Drug Resistance Profile (BeatAML2 n=31)
drg <- fread(file.path(tab_dir, "11b_beataml2_exvivo_drug_associations.csv"))
drg_hoxa <- drg[subtype == "CBFB_MYH11" & feature == "HOXA10-AS" & fdr < 0.05]
drg_hoxa <- drg_hoxa[order(rho_auc)]
drg_hoxa[, inhibitor := factor(inhibitor, levels = inhibitor)]

p5c <- ggplot(drg_hoxa, aes(x = rho_auc, y = inhibitor)) +
  geom_segment(aes(x = 0, xend = rho_auc, y = inhibitor, yend = inhibitor), color = "#FCA5A5", linewidth = 1.1) +
  geom_point(size = 3.2, color = "#DC2626") +
  geom_text(aes(label = sprintf("rho=+%.2f (FDR=%.3f)", rho_auc, fdr)), hjust = -0.08, size = 2.6, fontface = "bold", color = "#1F2937") +
  scale_x_continuous(limits = c(0, 0.96), expand = c(0, 0)) +
  labs(
    title = "C. BeatAML2 inv(16) Multi-Drug Resistance (11 Drugs FDR < 0.05)",
    subtitle = "HOXA10-AS-high inv(16) blasts resist mitotic (PLK1/Aurora) & SYK/PI3K/JAK/MET inhibitors",
    x = "Spearman rho with Ex Vivo Drug Resistance (AUC)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(axis.text.y = element_text(size = 8.2, face = "bold"))

# Panel D: RUNX1-RUNX1T1 Single-Cell Differentiation Trajectory (7 pts, 17,785 Blasts)
cbf_sc <- fread(file.path(tab_dir, "10e_sc_cbf_state_dissection.csv"))
r1_ord <- c("HSC_MPP", "LMPP", "EoBasoMast", "GMP", "ProMono", "Monocyte", "Late_Erythroid")
r1_traj <- cbf_sc[subtype == "RUNX1_RUNX1T1" & diff_state %in% r1_ord & n_cells >= 20,
                  .(RUNX1 = weighted.mean(RUNX1, n_cells, na.rm = TRUE),
                    RUNX1T1 = weighted.mean(RUNX1T1, n_cells, na.rm = TRUE),
                    FTX = weighted.mean(FTX, n_cells, na.rm = TRUE),
                    MIR181A1HG = weighted.mean(MIR181A1HG, n_cells, na.rm = TRUE),
                    LINC00649 = weighted.mean(LINC00649, n_cells, na.rm = TRUE),
                    `PROSER2-AS1` = weighted.mean(`PROSER2-AS1`, n_cells, na.rm = TRUE)),
                  by = diff_state]
r1_traj[, diff_state := factor(diff_state, levels = r1_ord)]
r1_l <- melt(r1_traj, id.vars = "diff_state", variable.name = "gene", value.name = "expr")
r1_l[, ltype := ifelse(gene %in% c("RUNX1", "RUNX1T1"), "Fusion Driver", ifelse(gene == "PROSER2-AS1", "Bulk #1 (Collapsed)", "SC Tier-A Survivor"))]

p5d <- ggplot(r1_l, aes(x = diff_state, y = expr, color = gene, linetype = ltype, group = gene)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.4) +
  scale_color_manual(values = c(
    "RUNX1" = "#111827", "RUNX1T1" = "#4B5563",
    "FTX" = "#0D9488", "MIR181A1HG" = "#2563EB", "LINC00649" = "#D97706",
    "PROSER2-AS1" = "#DC2626"
  ), name = "Gene") +
  scale_linetype_manual(values = c("Fusion Driver" = "dashed", "SC Tier-A Survivor" = "solid", "Bulk #1 (Collapsed)" = "dotted"), name = "Class") +
  labs(
    title = "D. t(8;21) Single-Cell Trajectory (7 pts, 17,785 Blasts)",
    subtitle = "SC Tier-A FTX/MIR181A1HG/cis-LINC00649 co-peak in HSC/LMPP/EoBasoMast; PROSER2-AS1 ~ 0",
    x = "Malignant Differentiation State", y = "Mean Normalized Expression (log1p CP10K)"
  ) +
  theme_pub(9.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, face = "bold", size = 8.0),
        legend.position = "right", legend.key.size = unit(0.38, "cm"))

fig5 <- (p5a | p5b) / (p5c | p5d) + plot_layout(heights = c(1.05, 1.0))
save_both(fig5, "Fig5_Fused_CBF_AML_HOXA10AS_DrugRes_and_t821_SC", 15.4, 10.6)

cat("\nALL 5 FINAL FUSED PUBLICATION FIGURES GENERATED SUCCESSFULLY!\n")
