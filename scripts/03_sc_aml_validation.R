suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(data.table)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed/sc_cache", recursive = TRUE, showWarnings = FALSE)

base_rds <- "D:/onedrive/03-仓储/09_大件/Zeng_2025_AML_21cohorts/测序数据"
s7 <- fread("data/processed/zeng_sc_patient_annotations.csv")
target_genes <- readLines("data/processed/sc_target_genes.txt")
target_genes <- unique(trimws(target_genes[nzchar(target_genes)]))

# Helper to safely extract raw counts matrix across Seurat v4/v5
get_counts_mat <- function(obj) {
  m <- tryCatch(
    LayerData(obj, assay = "RNA", layer = "counts"),
    error = function(e) NULL
  )
  if (is.null(m) || ncol(m) == 0) {
    m <- tryCatch(
      GetAssayData(obj, assay = "RNA", slot = "counts"),
      error = function(e) NULL
    )
  }
  if (is.null(m) || ncol(m) == 0) {
    m <- tryCatch(
      LayerData(obj, assay = "RNA", layer = "data"),
      error = function(e) GetAssayData(obj, assay = "RNA", slot = "data")
    )
  }
  m
}

# RDS cohorts covering NPM1, TP53, CBFB-MYH11, RUNX1-RUNX1T1 (ordered smallest -> largest)
rds_list <- c(
  "scAML_Kuusanmaki_2023_projected_cleaned.rds",
  "scAML_RodriguezMeira_2023_projected_cleaned.rds",
  "scAML_Wang_2024_projected_cleaned.rds",
  "scAML_Mumme_2023_AML_projected_cleaned.rds",
  "scAML_Zeng_2025_projected_cleaned.rds",
  "scAML_BeneytoCalabuig_2023_projected_cleaned.rds",
  "scAML_Ennis_2023_projected_cleaned.rds",
  "scAML_Naldini_2023_projected_cleaned.rds",
  "scAML_Lasry_2022_projected_cleaned.rds"
)

# Storage accumulators
pb_malig_list <- list()     # Malignant-only patient pseudobulk (log2 CPM of target genes)
pb_meta_list <- list()      # Patient-level metadata
malig_vs_norm_list <- list() # Gene detection & mean expr in Malignant vs Normal per subtype
within_state_list <- list()  # Within-patient, within-cell-state single-cell & metacell correlations

tasks <- list(
  list(subtype = "NPM1_mut", driver = "NPM1"),
  list(subtype = "TP53_mut", driver = "TP53"),
  list(subtype = "CBFB_MYH11", driver = "MYH11"),
  list(subtype = "CBFB_MYH11", driver = "CBFB"),
  list(subtype = "RUNX1_RUNX1T1", driver = "RUNX1T1"),
  list(subtype = "RUNX1_RUNX1T1", driver = "RUNX1")
)

cat("=== Processing 9 local Zeng_2025 AML scRNA-seq Seurat RDS cohorts ===\n")
for (rf in rds_list) {
  p <- file.path(base_rds, rf)
  if (!file.exists(p)) next
  cat("\n[LOAD]", rf, "...\n")
  obj <- tryCatch(readRDS(p), error = function(e) { cat("  SKIP ERROR:", conditionMessage(e), "\n"); NULL })
  if (is.null(obj)) next

  md <- obj@meta.data
  md$cell_bc <- rownames(md)
  # Match to S7 by SampleID_Unique == custombatch first, else PatientID == patientID
  s7_sub <- s7[!duplicated(custombatch)]
  md_m <- merge(md, s7_sub[, .(custombatch, NPM1_mut, TP53_mut, CBFB_MYH11, RUNX1_RUNX1T1, Key_Fusions, Key_Mutations, del17_17p, Hierarchy_Class)],
                by.x = "SampleID_Unique", by.y = "custombatch", all.x = TRUE, sort = FALSE)
  if (sum(!is.na(md_m$NPM1_mut)) == 0 && "PatientID" %in% colnames(md)) {
    s7_p <- s7[!duplicated(patientID)]
    md_m <- merge(md, s7_p[, .(patientID, NPM1_mut, TP53_mut, CBFB_MYH11, RUNX1_RUNX1T1, Key_Fusions, Key_Mutations, del17_17p, Hierarchy_Class)],
                  by.x = "PatientID", by.y = "patientID", all.x = TRUE, sort = FALSE)
  }
  # Keep only cells belonging to any of the 4 target subtypes
  md_m$is_target <- (replace(md_m$NPM1_mut, is.na(md_m$NPM1_mut), 0) == 1) |
                    (replace(md_m$TP53_mut, is.na(md_m$TP53_mut), 0) == 1) |
                    (replace(md_m$CBFB_MYH11, is.na(md_m$CBFB_MYH11), 0) == 1) |
                    (replace(md_m$RUNX1_RUNX1T1, is.na(md_m$RUNX1_RUNX1T1), 0) == 1)

  # Also prefer Diagnosis if Timepoint column exists (keep non-Control)
  if ("Timepoint" %in% colnames(md_m)) {
    md_m$is_target <- md_m$is_target & !(tolower(as.character(md_m$Timepoint)) %in% c("control", "healthy", "remission"))
  }

  keep_cells <- md_m$cell_bc[md_m$is_target]
  cat(sprintf("  Total cells=%d | Matched target-subtype cells=%d (unique samples=%d)\n",
              nrow(md), length(keep_cells), length(unique(md_m$SampleID_Unique[md_m$is_target]))))
  if (length(keep_cells) < 50) { rm(obj); gc(); next }

  counts <- get_counts_mat(obj)
  avail_genes <- intersect(target_genes, rownames(counts))
  sub_md <- md_m[match(keep_cells, md_m$cell_bc), ]
  sub_counts <- counts[avail_genes, keep_cells, drop = FALSE]
  # Total library size per cell from full counts matrix (critical for true CPM!)
  tot_umi <- Matrix::colSums(counts[, keep_cells, drop = FALSE])
  tot_umi[tot_umi <= 0] <- 1
  rm(obj, counts); gc()

  # Harmonized Zeng_2025 BoneMarrowMap convention:
  # - Malignant leukemic cells have non-NA Differentiation_State (and are not explicitly labeled Normal/preleukemic)
  # - Normal microenvironment/immune cells are T/B/NK/Plasma/Stromal (with Differentiation_State == NA) or labeled Normal
  nvm <- as.character(sub_md$NormalvsMalignant)
  ds  <- as.character(sub_md$Differentiation_State)
  ctb <- as.character(sub_md$predicted_CellType_Broad)
  norm_types <- c("B", "Naive B", "Memory B", "CD4 Memory T", "CD8 Memory T", "Naive T", "NK", "Plasma Cell", "Stromal", "T", "T_NK")
  explicit_norm <- grepl("normal|preleukemic|healthy", nvm, ignore.case = TRUE)
  is_norm <- (ctb %in% norm_types) | explicit_norm
  is_malig <- (!is.na(ds) & nzchar(ds) & !(ctb %in% norm_types) & !explicit_norm) |
              (grepl("malignant|tp53_multihit|tp53het|leukem|aml", nvm, ignore.case = TRUE) & !explicit_norm & !(ctb %in% norm_types))
  cat(sprintf("  Malignant=%d, Normal_Immune=%d, Other=%d | avail target genes=%d\n",
              sum(is_malig), sum(is_norm), sum(!is_malig & !is_norm), length(avail_genes)))

  # 1) Malignant vs Normal stats per subtype in this study
  for (st in c("NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1")) {
    idx_st <- which(replace(sub_md[[st]], is.na(sub_md[[st]]), 0) == 1)
    if (length(idx_st) < 50) next
    idx_m <- idx_st[is_malig[idx_st]]
    idx_n <- idx_st[is_norm[idx_st]]
    if (length(idx_m) >= 30) {
      # Sum UMI & detected cell counts so we can aggregate EXACTLY across all studies!
      sum_m <- Matrix::rowSums(sub_counts[, idx_m, drop = FALSE])
      det_m <- Matrix::rowSums(sub_counts[, idx_m, drop = FALSE] > 0)
      tot_m <- sum(tot_umi[idx_m])
      sum_n <- if (length(idx_n) >= 10) Matrix::rowSums(sub_counts[, idx_n, drop = FALSE]) else rep(0, length(avail_genes))
      det_n <- if (length(idx_n) >= 10) Matrix::rowSums(sub_counts[, idx_n, drop = FALSE] > 0) else rep(0, length(avail_genes))
      tot_n <- if (length(idx_n) >= 10) sum(tot_umi[idx_n]) else 0
      malig_vs_norm_list[[paste(rf, st, sep = "__")]] <- data.table(
        study = rf, subtype = st, gene = avail_genes,
        n_malig_cells = length(idx_m), tot_umi_malig = tot_m, sum_umi_malig = as.numeric(sum_m), det_malig = as.numeric(det_m),
        n_norm_cells = length(idx_n), tot_umi_norm = tot_n, sum_umi_norm = as.numeric(sum_n), det_norm = as.numeric(det_n)
      )
    }
  }

  # 2) Malignant-only Patient Pseudobulk (per SampleID_Unique)
  samp_ids <- unique(sub_md$SampleID_Unique)
  for (sid in samp_ids) {
    idx_s <- which(sub_md$SampleID_Unique == sid & is_malig)
    if (length(idx_s) < 50) next
    s_tot <- sum(tot_umi[idx_s])
    g_sum <- Matrix::rowSums(sub_counts[, idx_s, drop = FALSE])
    cpm_vec <- log2((as.numeric(g_sum) / s_tot) * 1e6 + 1)
    names(cpm_vec) <- avail_genes
    pb_malig_list[[sid]] <- cpm_vec
    first_r <- sub_md[idx_s[1], ]
    # Also compute cell-state proportions within malignant cells of this patient
    ct_tab <- table(as.character(sub_md$predicted_CellType_Broad[idx_s]))
    dom_ct <- if (length(ct_tab) > 0) names(which.max(ct_tab)) else NA_character_
    frac_hsc <- sum(grepl("HSC|MPP|LMPP|MEP", names(ct_tab)))
    pb_meta_list[[sid]] <- data.table(
      SampleID_Unique = sid,
      Study = as.character(first_r$Study),
      PatientID = as.character(first_r$PatientID),
      n_malig_cells = length(idx_s),
      tot_umi_malig = s_tot,
      dom_celltype = dom_ct,
      frac_primitive = mean(grepl("HSC|MPP|LMPP", as.character(sub_md$predicted_CellType_Broad[idx_s]))),
      frac_gmp = mean(grepl("GMP", as.character(sub_md$predicted_CellType_Broad[idx_s]))),
      frac_mono = mean(grepl("Mono|DC", as.character(sub_md$predicted_CellType_Broad[idx_s]))),
      NPM1_mut = as.integer(replace(first_r$NPM1_mut, is.na(first_r$NPM1_mut), 0)),
      TP53_mut = as.integer(replace(first_r$TP53_mut, is.na(first_r$TP53_mut), 0)),
      CBFB_MYH11 = as.integer(replace(first_r$CBFB_MYH11, is.na(first_r$CBFB_MYH11), 0)),
      RUNX1_RUNX1T1 = as.integer(replace(first_r$RUNX1_RUNX1T1, is.na(first_r$RUNX1_RUNX1T1), 0)),
      del17_17p = as.character(first_r$del17_17p),
      Hierarchy_Class = as.character(first_r$Hierarchy_Class)
    )
  }

  # 3) Within-Patient, Within-Cell-State Metacell & Single-Cell Correlation (eliminates patient + cell-type confounding!)
  set.seed(42)
  for (tk in tasks) {
    st <- tk$subtype; drv <- tk$driver
    if (!(drv %in% avail_genes)) next
    idx_st_malig <- which(replace(sub_md[[st]], is.na(sub_md[[st]]), 0) == 1 & is_malig)
    if (length(idx_st_malig) < 100) next

    # Group by (SampleID_Unique, predicted_CellType_Broad)
    grp_key <- paste(sub_md$SampleID_Unique[idx_st_malig], sub_md$predicted_CellType_Broad[idx_st_malig], sep = "||")
    grp_counts <- table(grp_key)
    valid_grps <- names(grp_counts[grp_counts >= 120]) # >= 120 cells => >= 6 metacells of 20 cells!
    if (length(valid_grps) == 0) next

    for (gk in valid_grps) {
      idx_g <- idx_st_malig[grp_key == gk]
      n_c <- length(idx_g)
      # Build metacells of 20 cells ordered by predicted_Pseudotime (if available) or random within same cell type
      pt <- sub_md$predicted_Pseudotime[idx_g]
      if (!all(is.na(pt))) {
        ord <- order(replace(pt, is.na(pt), median(pt, na.rm = TRUE)))
      } else {
        ord <- sample.int(n_c)
      }
      idx_ord <- idx_g[ord]
      n_mc <- floor(n_c / 20)
      mc_ids <- rep(seq_len(n_mc), each = 20)[seq_len(n_mc * 20)]
      idx_use <- idx_ord[seq_len(n_mc * 20)]

      mat_g <- sub_counts[, idx_use, drop = FALSE]
      umi_g <- tot_umi[idx_use]

      # Aggregate into metacell log2(CPM + 1)
      # Sparse indicator matrix (cells x metacells)
      M_ind <- sparseMatrix(i = seq_along(mc_ids), j = mc_ids, x = 1, dims = c(length(mc_ids), n_mc))
      mc_counts <- mat_g %*% M_ind
      mc_umi <- as.numeric(umi_g %*% M_ind)
      mc_logcpm <- log2(t(t(as.matrix(mc_counts)) / pmax(mc_umi, 1)) * 1e6 + 1)

      y_mc <- mc_logcpm[drv, ]
      if (sd(y_mc) < 1e-6) next

      # Also single-cell log1p(CP10K) & library-size residualized correlation
      sc_norm <- log1p(t(t(as.matrix(mat_g)) / pmax(umi_g, 1)) * 1e4)
      y_sc <- sc_norm[drv, ]
      log_umi <- log1p(umi_g)
      # Residualize driver against log_umi
      y_sc_res <- residuals(lm(y_sc ~ log_umi))

      # Compute metacell rho & library-adjusted single-cell rho for every expressed gene
      keep_g <- which(apply(mc_logcpm, 1, sd) > 1e-6 & rownames(mc_logcpm) != drv)
      if (length(keep_g) == 0) next

      rho_mc <- apply(mc_logcpm[keep_g, , drop = FALSE], 1, function(x) suppressWarnings(cor(x, y_mc, method = "spearman")))
      # Fast library-size residualized Pearson on single-cell
      X_sc <- sc_norm[keep_g, , drop = FALSE]
      z_u <- scale(log_umi)[, 1]
      X_sc_res <- X_sc - outer(as.numeric(X_sc %*% z_u) / sum(z_u^2), z_u)
      X_sc_res <- sweep(X_sc_res, 1, rowMeans(X_sc_res))
      y_r <- y_sc_res - mean(y_sc_res)
      denom <- sqrt(rowSums(X_sc_res^2) * sum(y_r^2))
      r_sc_adj <- ifelse(denom > 1e-8, as.numeric(X_sc_res %*% y_r) / denom, NA_real_)
      det_frac <- rowMeans(as.matrix(mat_g[keep_g, , drop = FALSE]) > 0)

      parts <- strsplit(gk, "\\|\\|")[[1]]
      within_state_list[[paste(rf, st, drv, gk, sep = "__")]] <- data.table(
        study = rf, subtype = st, driver_gene = drv,
        sample_id = parts[1], cell_type = parts[2],
        n_cells = n_c, n_metacells = n_mc,
        gene = rownames(mc_logcpm)[keep_g],
        det_frac = as.numeric(det_frac),
        rho_metacell = as.numeric(rho_mc),
        r_sc_libadj = as.numeric(r_sc_adj)
      )
    }
  }
}

cat("\n=== Aggregating Single-Cell Validation Results Across All Loaded Cohorts ===\n")

# Save 1: Malignant vs Normal cell-source dissection
mvn_raw <- rbindlist(malig_vs_norm_list, fill = TRUE)
mvn_agg <- mvn_raw[, .(
  n_studies = uniqueN(study),
  n_malig_cells = sum(n_malig_cells),
  n_norm_cells = sum(n_norm_cells),
  cpm_malig = (sum(sum_umi_malig) / pmax(sum(tot_umi_malig), 1)) * 1e6,
  cpm_norm = (sum(sum_umi_norm) / pmax(sum(tot_umi_norm), 1)) * 1e6,
  pct_det_malig = 100 * sum(det_malig) / pmax(sum(n_malig_cells), 1),
  pct_det_norm = 100 * sum(det_norm) / pmax(sum(n_norm_cells), 1)
), by = .(subtype, gene)]
mvn_agg[, log2fc_malig_vs_norm := log2((cpm_malig + 0.5) / (cpm_norm + 0.5))]
fwrite(mvn_agg, "results/tables/06a_sc_malig_vs_normal_source.csv")
cat("Saved 06a_sc_malig_vs_normal_source.csv:", nrow(mvn_agg), "rows\n")

# Print single-cell fusion proxy & driver specificity!
cat("\nSingle-Cell Malignant vs Normal Expression of Key Drivers:\n")
print(mvn_agg[gene %in% c("NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "GAS5", "ZFAS1", "SNHG6", "PROSER2-AS1", "MCM3AP-AS1", "LINC00649", "CASC15", "FGD5-AS1", "DHRS4-AS1", "NNT-AS1")][order(subtype, -cpm_malig)][1:30])

# Save 2: Malignant-Only Patient Pseudobulk Matrix & Correlations
pb_meta <- rbindlist(pb_meta_list, fill = TRUE)
all_g_pb <- sort(unique(unlist(lapply(pb_malig_list, names))))
pb_mat <- matrix(NA_real_, nrow = length(all_g_pb), ncol = length(pb_malig_list),
                 dimnames = list(all_g_pb, names(pb_malig_list)))
for (sid in names(pb_malig_list)) {
  v <- pb_malig_list[[sid]]
  pb_mat[names(v), sid] <- v
}
fwrite(pb_meta, "data/processed/sc_malignant_pseudobulk_meta.csv")
pb_df_out <- cbind(data.table(gene = rownames(pb_mat)), as.data.table(pb_mat))
fwrite(pb_df_out, "data/processed/sc_malignant_pseudobulk_log2cpm.csv")
cat(sprintf("\nMalignant-only pseudobulk patients: total=%d | NPM1=%d, TP53=%d, CBFB-MYH11=%d, RUNX1-RUNX1T1=%d\n",
            nrow(pb_meta), sum(pb_meta$NPM1_mut == 1), sum(pb_meta$TP53_mut == 1),
            sum(pb_meta$CBFB_MYH11 == 1), sum(pb_meta$RUNX1_RUNX1T1 == 1)))

pb_cor_rows <- list()
for (tk in tasks) {
  st <- tk$subtype; drv <- tk$driver
  sub_m <- pb_meta[get(st) == 1]
  if (nrow(sub_m) < 4 || !(drv %in% rownames(pb_mat))) next
  sids <- sub_m$SampleID_Unique
  y <- as.numeric(pb_mat[drv, sids])
  # Study + primitive/mono composition residualized
  for (g in rownames(pb_mat)) {
    if (g == drv) next
    x <- as.numeric(pb_mat[g, sids])
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 4 || sd(x[ok]) < 1e-6 || sd(y[ok]) < 1e-6) next
    ct_raw <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    # Study-adjusted partial correlation if >= 2 studies and n >= 8
    r_sadj <- NA_real_; p_sadj <- NA_real_
    if (sum(ok) >= 8 && length(unique(sub_m$Study[ok])) >= 2) {
      d_tmp <- data.frame(x = x[ok], y = y[ok], st = factor(sub_m$Study[ok]), fp = sub_m$frac_primitive[ok], fm = sub_m$frac_mono[ok])
      if (sum(ok) >= length(levels(d_tmp$st)) + 4) {
        rx <- residuals(lm(x ~ st + fp + fm, data = d_tmp))
        ry <- residuals(lm(y ~ st + fp + fm, data = d_tmp))
        ct_a <- suppressWarnings(cor.test(rx, ry, method = "spearman"))
        r_sadj <- as.numeric(ct_a$estimate); p_sadj <- as.numeric(ct_a$p.value)
      }
    }
    pb_cor_rows[[paste(st, drv, g, sep = "__")]] <- data.table(
      subtype = st, driver_gene = drv, gene = g,
      n_patients = sum(ok),
      sc_pb_rho_raw = as.numeric(ct_raw$estimate),
      sc_pb_p_raw = as.numeric(ct_raw$p.value),
      sc_pb_rho_study_state_adj = r_sadj,
      sc_pb_p_study_state_adj = p_sadj
    )
  }
}
pb_cor_dt <- rbindlist(pb_cor_rows, fill = TRUE)
fwrite(pb_cor_dt, "results/tables/06b_sc_malignant_pseudobulk_cor.csv")
cat("Saved 06b_sc_malignant_pseudobulk_cor.csv:", nrow(pb_cor_dt), "rows\n")

# Save 3: Within-Patient, Within-Cell-State Metacell & Single-Cell summary
ws_raw <- rbindlist(within_state_list, fill = TRUE)
fwrite(ws_raw, "results/tables/06c_sc_within_state_unit_level.csv")

ws_agg <- ws_raw[is.finite(rho_metacell), .(
  n_units = .N,
  n_patients = uniqueN(sample_id),
  total_cells = sum(n_cells),
  mean_det_frac = mean(det_frac, na.rm = TRUE),
  median_rho_metacell = median(rho_metacell, na.rm = TRUE),
  mean_rho_metacell = mean(rho_metacell, na.rm = TRUE),
  pct_pos_units = 100 * mean(rho_metacell > 0, na.rm = TRUE),
  median_r_sc_libadj = median(r_sc_libadj, na.rm = TRUE),
  wilcox_p_metacell = if (.N >= 5) suppressWarnings(wilcox.test(rho_metacell, mu = 0)$p.value) else NA_real_,
  wilcox_p_sc_libadj = if (sum(is.finite(r_sc_libadj)) >= 5) suppressWarnings(wilcox.test(r_sc_libadj[is.finite(r_sc_libadj)], mu = 0)$p.value) else NA_real_
), by = .(subtype, driver_gene, gene)]
fwrite(ws_agg, "results/tables/06d_sc_within_state_summary.csv")
cat("Saved 06d_sc_within_state_summary.csv:", nrow(ws_agg), "rows\n")

cat("\n=== Quick Preview: Top Within-Patient-Within-State Metacell Correlations per Subtype ===\n")
for (tk in tasks) {
  sub_w <- ws_agg[subtype == tk$subtype & driver_gene == tk$driver & n_units >= 3][order(-abs(median_rho_metacell))]
  cat(sprintf("\n[%s -> %s] units max=%d:\n", tk$subtype, tk$driver, if (nrow(sub_w)>0) max(sub_w$n_units) else 0))
  print(head(sub_w[, .(gene, n_units, n_patients, mean_det_frac = round(mean_det_frac, 3), med_mc_rho = round(median_rho_metacell, 3), med_sc_r = round(median_r_sc_libadj, 3), wilcox_p = signif(wilcox_p_metacell, 3))], 12))
}
cat("\n=== SINGLE-CELL VALIDATION COMPLETE ===\n")
