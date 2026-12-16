suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})

ss_root <- "C:/omics_data_repos/AML_StateSpace_2025"
h5_dir  <- file.path(ss_root, "测序数据")
dat_dir <- file.path(ss_root, "非测序数据/原文及配套资料/repository/R/data")
clin_fp <- file.path(ss_root, "非测序数据/细胞注释与核查/StateSpace_NPM1_clinical.csv")
out_dir <- "d:/onedrive/01-研究/2026-33 ncRNA_mRNA/results/tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== 1. Loading AML_StateSpace_2025 Metadata & Sample Clinical Table ===\n")
scm <- fread(file.path(dat_dir, "SingleCell_Metadata.csv.gz"))
clin <- fread(clin_fp)
samp_all <- fread(file.path(dat_dir, "sample_data.csv"))
cat("SingleCell_Metadata:", nrow(scm), "cells across", uniqueN(scm$orig.ident), "samples\n")
cat("StateSpace_NPM1_clinical:", nrow(clin), "NPM1 samples\n")
cat("Sample orig.ident examples:", paste(head(unique(scm$orig.ident), 8), collapse=", "), "\n")
cat("Sample cell barcode examples:", paste(head(scm$cell, 5), collapse=", "), "\n")

# Match .h5 files to NPM1 clinical samples
h5_files <- list.files(h5_dir, pattern = "\\.h5$", full.names = TRUE)
h5_names <- sub("\\.h5$", "", basename(h5_files))
npm1_samples <- unique(clin$Sample)
cat("Matched .h5 files in NPM1_clinical:", sum(h5_names %in% npm1_samples), "/", length(h5_files), "\n")
# Also check orig.ident match
npm1_h5_idx <- which(h5_names %in% npm1_samples)
if (length(npm1_h5_idx) == 0) {
  # Fallback: match against sample_data.csv PapaemClass_short == "NPM1"
  npm1_ids <- unique(samp_all[PapaemClass_short == "NPM1"]$PatientID)
  npm1_h5_idx <- which(h5_names %in% npm1_ids)
  cat("Fallback matched .h5 via sample_data:", length(npm1_h5_idx), "\n")
}
# Use ALL .h5 files in NPM1_clinical (or all matched NPM1 samples)
target_genes <- c("NPM1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG8", "SNHG6", "SNHG5", "DANCR",
                  "HOXA9", "HOXA10", "HOXA10-AS", "MEIS1", "BCL2", "MCL1", "LINC00649",
                  "CKMT2-AS1", "HCG18", "MCM3AP-AS1", "OIP5-AS1", "NNT-AS1", "FTX", "MIR181A1HG",
                  "MKI67", "TOP2A", "CD14", "LYZ", "S100A9", "CD34", "CD3D", "RPL5", "RPS6")

geno_dir <- file.path(dat_dir, "single_cell_mutation_data")

ws_unit_rows <- list()
geno_rows <- list()
adt_cor_rows <- list()
state_traj_rows <- list()

# Pre-index scm by orig.ident (strip suffix from cell barcode if needed)
scm[, bc_clean := sub(".*_", "", sub("-[0-9]+$", "", cell))]
scm[, orig_clean := sub("-.*", "", orig.ident)]

cat(sprintf("Processing %d NPM1-mutated CITE-seq .h5 samples...\n", length(npm1_h5_idx)))
n_proc <- 0L
total_malig_cells <- 0L

for (idx in npm1_h5_idx) {
  sname <- h5_names[idx]
  fp <- h5_files[idx]
  m <- tryCatch(Read10X_h5(fp, use.names = TRUE), error = function(e) NULL)
  if (is.null(m)) next
  rna <- if (is.list(m)) m[["Gene Expression"]] else m
  adt <- if (is.list(m) && "Antibody Capture" %in% names(m)) m[["Antibody Capture"]] else NULL
  
  # Clean barcodes
  bcs <- sub("-[0-9]+$", "", colnames(rna))
  colnames(rna) <- bcs
  if (!is.null(adt)) colnames(adt) <- sub("-[0-9]+$", "", colnames(adt))
  
  # Match metadata
  sm <- scm[orig.ident == sname | orig_clean == sname]
  if (nrow(sm) == 0) next
  # Match on bc_clean
  sm <- sm[!duplicated(bc_clean)]
  common_bc <- intersect(bcs, sm$bc_clean)
  if (length(common_bc) < 100) next
  
  sm <- sm[match(common_bc, bc_clean)]
  rna_sub <- rna[, common_bc, drop = FALSE]
  lib_sz <- Matrix::colSums(rna_sub)
  keep_g <- intersect(target_genes, rownames(rna_sub))
  if (!("NPM1" %in% keep_g) || !("NEAT1" %in% keep_g)) next
  
  # Log1p CP10K for target genes (fast sparse!)
  sub_cnt <- as.matrix(rna_sub[keep_g, , drop = FALSE])
  norm_mat <- log1p(sweep(sub_cnt, 2, pmax(lib_sz, 1), "/") * 1e4)
  
  # Malignant myeloid states vs Normal immune (T/B/NK)
  malig_states <- c("HSC", "LMPP", "Progenitor cells", "GMP", "Monocytes", "Dendritic cells")
  imm_states   <- c("T-cells", "B-cells", "NK-cells")
  
  # Load single-cell NPM1 genotype if available!
  gfp <- file.path(geno_dir, paste0(sname, "_genotype_table.csv"))
  npm1_mut_flag <- rep(NA_character_, length(common_bc))
  if (file.exists(gfp)) {
    gd <- fread(gfp)
    if (all(c("cell", "NPM1_Mut", "NPM1_WT") %in% names(gd))) {
      gd[, bc_clean := sub(".*_", "", sub("-[0-9]+$", "", cell))]
      gd <- gd[!duplicated(bc_clean)]
      m_idx <- match(common_bc, gd$bc_clean)
      ok_g <- !is.na(m_idx)
      mut_r <- gd$NPM1_Mut[m_idx[ok_g]]
      wt_r  <- gd$NPM1_WT[m_idx[ok_g]]
      npm1_mut_flag[ok_g] <- ifelse(mut_r > 0, "NPM1_Mut_Cell",
                                    ifelse(wt_r > 0 & mut_r == 0, "NPM1_WT_Cell", "Uncovered"))
    }
  }
  
  n_proc <- n_proc + 1L
  is_malig <- sm$celltype.l3 %in% malig_states
  is_imm   <- sm$celltype.l3 %in% imm_states
  total_malig_cells <- total_malig_cells + sum(is_malig)
  
  # A) Compare genetically confirmed NPM1_Mut_Cell vs NPM1_WT_Cell (and Malignant vs Normal Immune)
  for (g in intersect(c("NEAT1", "NPM1", "ZFAS1", "SNHG8", "HOXA10-AS", "HOXA9", "LINC00649", "BCL2", "MCL1", "CD3D", "CD14"), keep_g)) {
    v_mut <- norm_mat[g, npm1_mut_flag == "NPM1_Mut_Cell"]
    v_wt  <- norm_mat[g, npm1_mut_flag == "NPM1_WT_Cell"]
    v_mal <- norm_mat[g, is_malig]
    v_imm <- norm_mat[g, is_imm]
    cpm_mal <- mean(sub_cnt[g, is_malig] / pmax(lib_sz[is_malig], 1) * 1e6)
    cpm_imm <- if (sum(is_imm) >= 10) mean(sub_cnt[g, is_imm] / pmax(lib_sz[is_imm], 1) * 1e6) else NA_real_
    geno_rows[[length(geno_rows) + 1L]] <- data.table(
      sample = sname, gene = g,
      n_mut = length(v_mut), n_wt = length(v_wt),
      mean_mut = if (length(v_mut) >= 10) mean(v_mut) else NA_real_,
      mean_wt  = if (length(v_wt) >= 10) mean(v_wt) else NA_real_,
      n_malig = sum(is_malig), n_imm = sum(is_imm),
      cpm_malig = cpm_mal, cpm_imm = cpm_imm
    )
  }
  
  # B) Differentiation state trajectory (HSC -> LMPP -> Progenitor -> GMP -> Monocytes)
  for (st in malig_states) {
    si <- which(sm$celltype.l3 == st)
    if (length(si) < 20) next
    row_st <- data.table(sample = sname, state = st, n_cells = length(si))
    for (g in intersect(c("NEAT1", "NPM1", "ZFAS1", "SNHG8", "HOXA10-AS", "HOXA9", "BCL2", "MCL1", "MKI67", "LINC00649"), keep_g)) {
      row_st[[g]] <- mean(norm_mat[g, si])
    }
    state_traj_rows[[length(state_traj_rows) + 1L]] <- row_st
    
    # C) Within-patient within-state metacell Spearman correlation with NPM1 (same methodology as Zeng 2025!)
    if (length(si) >= 60) {
      set.seed(42)
      n_mc <- min(30L, max(6L, as.integer(floor(length(si) / 15))))
      grp_id <- sample(rep(seq_len(n_mc), length.out = length(si)))
      # Aggregate raw counts per metacell then normalize CPM
      mc_lib <- as.numeric(tapply(lib_sz[si], grp_id, sum))
      drv_mc <- log1p(as.numeric(tapply(sub_cnt["NPM1", si], grp_id, sum)) / pmax(mc_lib, 1) * 1e4)
      if (sd(drv_mc) > 0) {
        for (g in setdiff(keep_g, "NPM1")) {
          g_mc <- log1p(as.numeric(tapply(sub_cnt[g, si], grp_id, sum)) / pmax(mc_lib, 1) * 1e4)
          if (sd(g_mc) > 0) {
            rho_v <- suppressWarnings(cor(g_mc, drv_mc, method = "spearman"))
            ws_unit_rows[[length(ws_unit_rows) + 1L]] <- data.table(
              sample = sname, state = st, n_cells = length(si), n_mc = n_mc,
              gene = g, rho_npm1 = rho_v
            )
          }
        }
      }
    }
  }
  
  # D) CITE-seq Surface Protein (ADT) correlation inside Malignant cells (CLR normalized!)
  if (!is.null(adt) && sum(is_malig) >= 100) {
    adt_m <- as.matrix(adt[, common_bc[is_malig], drop = FALSE])
    # Drop isotype & zero-var proteins; merge TotalSeqA/B base protein name
    adt_clr <- log1p(sweep(adt_m, 2, pmax(colSums(adt_m), 1), "/") * 1e4)
    # Collapse duplicate A/B antibody tags if present (take higher mean)
    prot_base <- sub("_TotalSeq.*", "", rownames(adt_clr))
    keep_p <- !grepl("Isotype", prot_base, ignore.case = TRUE)
    adt_clr <- adt_clr[keep_p, , drop = FALSE]
    prot_base <- prot_base[keep_p]
    # Pick highest-mean tag per protein
    p_means <- rowMeans(adt_clr)
    ord_p <- order(p_means, decreasing = TRUE)
    adt_clr <- adt_clr[ord_p, , drop = FALSE]
    prot_base <- prot_base[ord_p]
    uniq_idx <- !duplicated(prot_base)
    adt_clr <- adt_clr[uniq_idx, , drop = FALSE]
    rownames(adt_clr) <- prot_base[uniq_idx]
    
    # Correlate key RNAs vs measured single-cell surface proteins (ADT) across malignant cells
    for (g in intersect(c("NEAT1", "NPM1", "ZFAS1", "SNHG8", "HOXA10-AS", "HOXA9", "BCL2", "MCL1", "LINC00649"), keep_g)) {
      xv <- norm_mat[g, is_malig]
      if (sd(xv) == 0) next
      for (p in rownames(adt_clr)) {
        yv <- adt_clr[p, ]
        if (sd(yv) == 0) next
        r_p <- suppressWarnings(cor(xv, yv, method = "spearman"))
        adt_cor_rows[[length(adt_cor_rows) + 1L]] <- data.table(
          sample = sname, n_malig = sum(is_malig), gene = g, adt_protein = p, rho_adt = r_p
        )
      }
    }
  }
}

cat(sprintf("DONE processing %d independent NPM1-mut CITE-seq samples (%d malignant cells)!\n", n_proc, total_malig_cells))

# Summarize A: Within-state replication
ws_dt <- rbindlist(ws_unit_rows)
ws_sum <- ws_dt[, .(
  n_units = .N,
  n_patients = uniqueN(sample),
  total_cells = sum(n_cells),
  median_rho = median(rho_npm1, na.rm = TRUE),
  mean_rho = mean(rho_npm1, na.rm = TRUE),
  pct_neg = mean(rho_npm1 < 0, na.rm = TRUE) * 100,
  wilcox_p = tryCatch(wilcox.test(rho_npm1, mu = 0)$p.value, error = function(e) NA_real_)
), by = gene][order(median_rho)]
fwrite(ws_sum, file.path(out_dir, "15a_statespace_sc_within_state_replication.csv"))
cat("\n=== 15a: Independent StateSpace 2025 Within-State Replication (NPM1-mut) ===\n")
print(ws_sum[, .(gene, n_patients, n_units, median_rho = round(median_rho, 3), wilcox_p = signif(wilcox_p, 3))])

# Summarize B: Genotyped NPM1_Mut vs NPM1_WT + Malig vs Immune
geno_dt <- rbindlist(geno_rows)
geno_sum <- geno_dt[, .(
  n_pts_geno = sum(!is.na(mean_mut) & !is.na(mean_wt)),
  med_mut = median(mean_mut, na.rm = TRUE),
  med_wt  = median(mean_wt, na.rm = TRUE),
  p_mut_vs_wt = tryCatch(wilcox.test(mean_mut[!is.na(mean_mut) & !is.na(mean_wt)],
                                     mean_wt[!is.na(mean_mut) & !is.na(mean_wt)], paired = TRUE)$p.value,
                         error = function(e) NA_real_),
  med_cpm_malig = median(cpm_malig, na.rm = TRUE),
  med_cpm_imm   = median(cpm_imm, na.rm = TRUE),
  log2fc_malig_imm = log2((mean(cpm_malig, na.rm = TRUE) + 0.5) / (mean(cpm_imm, na.rm = TRUE) + 0.5))
), by = gene]
fwrite(geno_sum, file.path(out_dir, "15b_statespace_genotyped_mut_vs_wt.csv"))
cat("\n=== 15b: Genotyped NPM1_Mut vs NPM1_WT & Malignant vs Normal Immune ===\n")
print(geno_sum[, .(gene, n_pts_geno, med_mut = round(med_mut, 3), med_wt = round(med_wt, 3),
                   p_mut_vs_wt = signif(p_mut_vs_wt, 3), log2fc_malig_imm = round(log2fc_malig_imm, 2))])

# Summarize C: CITE-seq ADT surface protein correlations
adt_dt <- rbindlist(adt_cor_rows)
adt_sum <- adt_dt[, .(
  n_patients = uniqueN(sample),
  median_rho = median(rho_adt, na.rm = TRUE),
  mean_rho   = mean(rho_adt, na.rm = TRUE),
  wilcox_p   = tryCatch(wilcox.test(rho_adt, mu = 0)$p.value, error = function(e) NA_real_)
), by = .(gene, adt_protein)][order(gene, -abs(median_rho))]
fwrite(adt_sum, file.path(out_dir, "15c_statespace_citeseq_adt_protein_cor.csv"))
cat("\n=== 15c: Top Single-Cell CITE-seq Surface Protein (ADT) Correlations for NEAT1 & NPM1 ===\n")
print(adt_sum[gene %in% c("NEAT1", "NPM1", "ZFAS1", "HOXA10-AS") & abs(median_rho) >= 0.08][order(gene, -median_rho)])

# Save state trajectory
traj_dt <- rbindlist(state_traj_rows)
fwrite(traj_dt, file.path(out_dir, "15d_statespace_sc_trajectory.csv"))
cat("\n=== 15d: StateSpace 2025 Independent Differentiation Trajectory ===\n")
print(traj_dt[, .(n_pts = .N, NEAT1 = round(weighted.mean(NEAT1, n_cells), 3),
                  NPM1 = round(weighted.mean(NPM1, n_cells), 3),
                  ZFAS1 = round(weighted.mean(ZFAS1, n_cells), 3),
                  SNHG8 = round(weighted.mean(SNHG8, n_cells), 3),
                  MKI67 = round(weighted.mean(MKI67, n_cells), 3)), by = state])
