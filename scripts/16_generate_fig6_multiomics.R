suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

base_dir <- "d:/onedrive/01-研究/2026-33 ncRNA_mRNA"
tab_dir  <- file.path(base_dir, "results/tables")
fig_dir  <- file.path(base_dir, "results/figures")

theme_pub <- function(base_size = 9.5) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.2, hjust = 0, color = "#111827"),
      plot.subtitle = element_text(size = base_size - 0.8, color = "#4B5563", margin = margin(b = 6)),
      axis.title = element_text(face = "bold", size = base_size - 0.3, color = "#1F2937"),
      axis.text = element_text(size = base_size - 1.0, color = "#374151"),
      legend.title = element_text(face = "bold", size = base_size - 1.0),
      legend.text = element_text(size = base_size - 1.2),
      legend.background = element_rect(fill = NA, color = NA),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.35),
      plot.margin = margin(8, 12, 8, 8)
    )
}

# ==============================================================================
# Panel A: StateSpace 2025 Independent Within-State Replication (12 pts, 44,891 blasts)
# ==============================================================================
d15a <- fread(file.path(tab_dir, "15a_statespace_sc_within_state_replication.csv"))
keep_a <- c("NEAT1", "MALAT1", "S100A9", "LYZ", "CD14", "CKMT2-AS1", "HCG18", "NNT-AS1", "MCM3AP-AS1",
            "ZFAS1", "SNHG8", "RPS6", "RPL5")
pa_df <- d15a[gene %in% keep_a]
pa_df[, cls := fcase(
  gene %in% c("NEAT1", "MALAT1"), "SC State Axis (Replicated Neg.)",
  gene %in% c("S100A9", "LYZ", "CD14"), "Myeloid Maturation Anchor",
  gene %in% c("ZFAS1", "SNHG8"), "5'-TOP lncRNA (Replicated Pos.)",
  gene %in% c("RPL5", "RPS6"), "Ribosomal Coding Anchor",
  default = "Global Promiscuous (Collapsed NS)"
)]
pa_df[, sig_txt := ifelse(wilcox_p < 1e-4, sprintf("%+.2f***", median_rho),
                   ifelse(wilcox_p < 0.01, sprintf("%+.2f**", median_rho),
                   ifelse(wilcox_p < 0.05, sprintf("%+.2f*", median_rho),
                          sprintf("%+.2f (NS)", median_rho))))]
pa_df <- pa_df[order(median_rho)]
pa_df[, gene := factor(gene, levels = gene)]

pal_a <- c(
  "SC State Axis (Replicated Neg.)" = "#0D9488",
  "Myeloid Maturation Anchor" = "#64748B",
  "Global Promiscuous (Collapsed NS)" = "#DC2626",
  "5'-TOP lncRNA (Replicated Pos.)" = "#7C3AED",
  "Ribosomal Coding Anchor" = "#1D4ED8"
)

p6a <- ggplot(pa_df, aes(x = median_rho, y = gene, fill = cls)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sig_txt, hjust = ifelse(median_rho >= 0, -0.08, 1.08)),
            size = 2.6, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = pal_a, name = NULL) +
  scale_x_continuous(limits = c(-0.34, 0.46)) +
  labs(
    title = "A. Independent scRNA-seq Replication (StateSpace 2025, 44,891 Blasts)",
    subtitle = "Within-patient within-state metacell rho with NPM1 (12 NPM1m pts, 54 units)",
    x = "Median Within-State Metacell Spearman rho with NPM1", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "bold")) +
  guides(fill = guide_legend(nrow = 2))

# ==============================================================================
# Panel B: Direct Single-Cell NPM1 Mutation Genotyping (NPM1_Mut vs NPM1_WT Cells)
# ==============================================================================
d15b <- fread(file.path(tab_dir, "15b_statespace_genotyped_mut_vs_wt.csv"))
keep_b <- c("HOXA10-AS", "HOXA9", "MCL1", "ZFAS1", "NEAT1", "NPM1", "SNHG8", "BCL2", "LINC00649", "CD3D")
pb_df <- d15b[gene %in% keep_b]
pb_df[, log2_mut_wt := log2((med_mut + 0.005) / (med_wt + 0.005))]
pb_df[, grp := ifelse(log2_mut_wt < -0.5, "Enriched in NPM1-WT Normal Cells",
                      ifelse(p_mut_vs_wt < 0.05 & log2_mut_wt > 0.3, "Enriched in NPM1-Mut Malignant Clone", "Shared / Moderate"))]
pb_df <- pb_df[order(log2_mut_wt)]
pb_df[, gene := factor(gene, levels = gene)]
pb_df[, lbl := sprintf("%+.2f (p=%.1e)", log2_mut_wt, p_mut_vs_wt)]

p6b <- ggplot(pb_df, aes(x = log2_mut_wt, y = gene, fill = grp)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.68) +
  geom_text(aes(label = lbl, hjust = ifelse(log2_mut_wt >= 0, -0.06, 1.06)),
            size = 2.55, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c(
    "Enriched in NPM1-WT Normal Cells" = "#DC2626",
    "Enriched in NPM1-Mut Malignant Clone" = "#0D9488",
    "Shared / Moderate" = "#64748B"
  ), name = NULL) +
  scale_x_continuous(limits = c(-8.8, 3.2)) +
  labs(
    title = "B. Direct Single-Cell NPM1 Genotyping (Mut vs WT Same Marrow)",
    subtitle = "LINC00649 is ~10x higher in NPM1-WT normal cells (p=0.012); HOXA10-AS is strictly NPM1-Mut",
    x = "log2 Ratio (NPM1_Mut Malignant / NPM1_WT Normal Cells, 12 Paired pts)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "bold")) +
  guides(fill = guide_legend(nrow = 2))

# ==============================================================================
# Panel C: CITE-seq Surface Protein (ADT) Mirror Polarity (CD117 vs C3AR)
# ==============================================================================
d15c <- fread(file.path(tab_dir, "15c_statespace_citeseq_adt_protein_cor.csv"))
pc_df <- d15c[gene %in% c("NEAT1", "NPM1", "ZFAS1") & adt_protein %in% c("CD117", "C3AR")]
pc_df[, adt_lbl := ifelse(adt_protein == "CD117", "CD117 (c-KIT)\nPrimitive Progenitor Surface Protein",
                          "C3AR (Complement Receptor)\nMonocytic/Stress Surface Protein")]
pc_df[, gene := factor(gene, levels = c("NPM1", "ZFAS1", "NEAT1"))]
pc_df[, p_lbl := sprintf("%+.2f\n(p=%.3f)", median_rho, wilcox_p)]

p6c <- ggplot(pc_df, aes(x = gene, y = median_rho, fill = gene)) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.60) +
  geom_text(aes(label = p_lbl, y = ifelse(median_rho >= 0, median_rho + 0.065, median_rho - 0.075)),
            size = 2.75, fontface = "bold", lineheight = 0.9, color = "#111827") +
  facet_wrap(~ adt_lbl) +
  scale_fill_manual(values = c("NPM1" = "#DC2626", "ZFAS1" = "#7C3AED", "NEAT1" = "#0D9488"), name = NULL) +
  scale_y_continuous(limits = c(-0.42, 0.48)) +
  labs(
    title = "C. Single-Cell CITE-seq Measured Surface Protein (ADT) Mirror Polarity",
    subtitle = "NEAT1 vs NPM1/ZFAS1 show exact opposite polarity against measured CD117 & C3AR proteins",
    x = NULL, y = "Median Within-Patient Single-Cell rho (RNA vs Surface ADT)"
  ) +
  theme_pub(9.5) +
  theme(legend.position = "none", axis.text.x = element_text(face = "bold", size = 9.2))

# ==============================================================================
# Panel D: Layer F7 Quantitative TMT Mass-Spec Proteome Decoupling (CCLE Gygi 2020)
# ==============================================================================
d16b <- fread(file.path(tab_dir, "16b_ccle_ncrna_to_mrna_vs_protein_decoupling.csv"))
# Curate the cleanest representative paired comparisons (Heme n=40 & Pan-cancer n=371)
sel_d <- rbindlist(list(
  d16b[scope == "Hematopoietic_All" & driver == "RUNX1" & ncRNA == "MIR181A1HG", .(label = "MIR181A1HG -> RUNX1 (Heme, n=40)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Proteome-Coupled Anchor")],
  d16b[scope == "PanCancer_CCLE"    & driver == "RUNX1" & ncRNA == "LINC00649",  .(label = "Cis LINC00649 -> RUNX1 (Pan, n=371)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Proteome-Coupled Anchor")],
  d16b[scope == "PanCancer_CCLE"    & driver == "RPL5"  & ncRNA == "GAS5",       .(label = "GAS5 -> RPL5 (Pan, n=371)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "Hematopoietic_All" & driver == "NPM1"  & ncRNA == "GAS5",       .(label = "GAS5 -> NPM1 (Heme, n=40)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "PanCancer_CCLE"    & driver == "NPM1"  & ncRNA == "SNHG6",      .(label = "SNHG6 -> NPM1 (Pan, n=371)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "Hematopoietic_All" & driver == "NPM1"  & ncRNA == "SNHG6",      .(label = "SNHG6 -> NPM1 (Heme, n=40)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "PanCancer_CCLE"    & driver == "CBFB"  & ncRNA == "FGD5-AS1",   .(label = "FGD5-AS1 -> CBFB (Pan, n=371)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "PanCancer_CCLE"    & driver == "CBFB"  & ncRNA == "HCG18",      .(label = "HCG18 -> CBFB (Pan, n=371)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "Hematopoietic_All" & driver == "TP53"  & ncRNA == "ENTPD1-AS1", .(label = "ENTPD1-AS1 -> TP53 (Heme, n=40)", rho_m = rho_nc_to_mRNA, rho_p = rho_nc_to_Protein, pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")],
  d16b[scope == "PanCancer_CCLE"    & driver == "TP53"  & ncRNA == "LINC-PINT",  .(label = "LINC-PINT -> TP53 (Pan, n=371)", rho_m = abs(rho_nc_to_mRNA), rho_p = abs(rho_nc_to_Protein), pp = p_nc_to_Protein, grp = "Decoupled at Protein Level")]
))
# Keep signed values for transparency except note LINC-PINT is negative in subtitle — actually let's plot SIGNED for ALL rows cleanly!
sel_d[label == "LINC-PINT -> TP53 (Pan, n=371)", `:=`(
  rho_m = d16b[scope == "PanCancer_CCLE" & driver == "TP53" & ncRNA == "LINC-PINT"]$rho_nc_to_mRNA[1],
  rho_p = d16b[scope == "PanCancer_CCLE" & driver == "TP53" & ncRNA == "LINC-PINT"]$rho_nc_to_Protein[1]
)]
sel_d[, label := factor(label, levels = rev(label))]
sel_l <- melt(sel_d[, .(label, grp, `ncRNA vs Driver mRNA` = rho_m, `ncRNA vs TMT Protein` = rho_p)],
              id.vars = c("label", "grp"), variable.name = "layer", value.name = "rho")
sel_d[, prot_lbl := ifelse(pp < 0.001, sprintf("Prot: %+.2f***", rho_p),
                    ifelse(pp < 0.05,  sprintf("Prot: %+.2f*", rho_p),
                                       sprintf("Prot: %+.2f (NS)", rho_p)))]

p6d <- ggplot(sel_l, aes(x = rho, y = label, color = layer, group = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_line(color = "#CBD5E1", linewidth = 1.2) +
  geom_point(size = 3.3) +
  geom_text(data = sel_d, aes(x = 0.61, y = label, label = prot_lbl),
            inherit.aes = FALSE, hjust = 0, size = 2.55, fontface = "bold",
            color = ifelse(sel_d$grp == "Proteome-Coupled Anchor", "#0F766E", "#6B7280")) +
  scale_color_manual(values = c("ncRNA vs Driver mRNA" = "#F59E0B", "ncRNA vs TMT Protein" = "#1D4ED8"), name = "Omics Layer") +
  scale_x_continuous(limits = c(-0.30, 0.92), breaks = c(-0.2, 0, 0.2, 0.4, 0.6)) +
  labs(
    title = "D. Layer F7: Mass-Spec Proteome Decoupling (CCLE TMT Proteomics)",
    subtitle = "GAS5/SNHG6/FGD5-AS1/HCG18/LINC-PINT evaporate at protein layer; only RUNX1 anchors persist",
    x = "Spearman Correlation (RNA-seq vs Quantitative TMT Protein)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.9, face = "bold"))

fig6 <- (p6a | p6b) / (p6c | p6d) + plot_layout(heights = c(1.05, 1.05))
ggsave(file.path(fig_dir, "Fig6_Fused_MultiOmics_CITEseq_Genotyping_and_Proteome_F7.png"), fig6, width = 15.4, height = 10.6, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Fig6_Fused_MultiOmics_CITEseq_Genotyping_and_Proteome_F7.pdf"), fig6, width = 15.4, height = 10.6, device = cairo_pdf, bg = "white")
cat("Saved Fig6_Fused_MultiOmics_CITEseq_Genotyping_and_Proteome_F7.png & .pdf!\n")
