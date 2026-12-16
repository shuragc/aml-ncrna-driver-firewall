suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(data.table)
})

base_rds <- "D:/onedrive/03-仓储/09_大件/Zeng_2025_AML_21cohorts/测序数据"
s7 <- fread("data/processed/zeng_sc_patient_annotations_expanded.csv")
target_genes <- unique(trimws(readLines("data/processed/sc_target_genes_expanded.txt")))
target_genes <- target_genes[nzchar(target_genes)]

get_counts_mat <- function(obj) {
  m <- tryCatch(LayerData(obj, assay = "RNA", layer = "counts"), error = function(e) NULL)
  if (is.null(m) || ncol(m) == 0) m <- tryCatch(GetAssayData(obj, assay = "RNA", slot = "counts"), error = function(e) NULL)
  if (is.null(m) || ncol(m) == 0) m <- tryCatch(LayerData(obj, assay = "RNA", layer = "data"), error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
  m
}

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

new_tasks <- list(
  list(subtype = "FLT3_ITD", driver = "FLT3"),
  list(subtype = "DNMT3A_mut", driver = "DNMT3A"),
  list(subtype = "IDH1_mut", driver = "IDH1"),
  list(subtype = "IDH2_mut", driver = "IDH2"),
  list(subtype = "KMT2A_r", driver = "HOXA9"),
  list(subtype = "KMT2A_r", driver = "MEIS1")
)

pb_malig_list <- list()
pb_meta_list <- list()
mvn_list <- list()
ws_list <- list()
npm1_neat1_state_list <- list()  # Deep Dive 1: NEAT1 vs NPM1/GAS5 across NPM1-mut cell states & quiescence!
cbf_sc_state_list <- list()      # Deep Dive 2: RUNX1T1/FTX/LINC00649/MIR181A1HG & HOXA10-AS across CBF-AML states!

norm_types <- c("B", "Naive B", "Memory B", "CD4 Memory T", "CD8 Memory T", "Naive T", "NK", "Plasma Cell", "Stromal", "T", "T_NK")

for (rf in rds_list) {
  p <- file.path(base_rds, rf)
  if (!file.exists(p)) next
  cat("\n[LOAD]", rf, "...\n")
  obj <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.null(obj)) next

  md <- obj@meta.data
  md$cell_bc <- rownames(md)
  s7_sub <- s7[!duplicated(custombatch)]
  flag_cols <- c("NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1", "FLT3_ITD", "DNMT3A_mut", "IDH1_mut", "IDH2_mut", "KMT2A_r")
  md_m <- merge(md, s7_sub[, c("custombatch", flag_cols, "Hierarchy_Class"), with = FALSE],
                by.x = "SampleID_Unique", by.y = "custombatch", all.x = TRUE, sort = FALSE)
  if (sum(!is.na(md_m$NPM1_mut)) == 0 && "PatientID" %in% colnames(md)) {
    s7_p <- s7[!duplicated(patientID)]
    md_m <- merge(md, s7_p[, c("patientID", flag_cols, "Hierarchy_Class"), with = FALSE],
                  by.x = "PatientID", by.y = "patientID", all.x = TRUE, sort = FALSE)
  }
  for (fc in flag_cols) md_m[[fc]] <- ifelse(is.na(md_m[[fc]]), 0L, as.integer(md_m[[fc]]))
  md_m$any_target <- Reduce(`|`, lapply(flag_cols, function(fc) md_m[[fc]] == 1L))
  if ("Timepoint" %in% colnames(md_m)) {
    md_m$any_target <- md_m$any_target & !(tolower(as.character(md_m$Timepoint)) %in% c("control", "healthy", "remission"))
  }

  keep_cells <- md_m$cell_bc[md_m$any_target]
  if (length(keep_cells) < 50) { rm(obj); gc(); next }

  counts <- get_counts_mat(obj)
  avail_genes <- intersect(target_genes, rownames(counts))
  sub_md <- md_m[match(keep_cells, md_m$cell_bc), ]
  sub_counts <- counts[avail_genes, keep_cells, drop = FALSE]
  tot_umi <- Matrix::colSums(counts[, keep_cells, drop = FALSE])
  tot_umi[tot_umi <= 0] <- 1
  rm(obj, counts); gc()

  nvm <- as.character(sub_md$NormalvsMalignant)
  ds  <- as.character(sub_md$Differentiation_State)
  ctb <- as.character(sub_md$predicted_CellType_Broad)
  explicit_norm <- grepl("normal|preleukemic|healthy", nvm, ignore.case = TRUE)
  is_norm <- (ctb %in% norm_types) | explicit_norm
  is_malig <- (!is.na(ds) & nzchar(ds) & !(ctb %in% norm_types) & !explicit_norm) |
              (grepl("malignant|tp53_multihit|tp53het|leukem|aml", nvm, ignore.case = TRUE) & !explicit_norm & !(ctb %in% norm_types))
  cat(sprintf("  Matched=%d | Malignant=%d | Normal=%d | genes=%d\n", length(keep_cells), sum(is_malig), sum(is_norm), length(avail_genes)))

  # 1) Malignant vs Normal stats for the 5 new subtypes
  for (st in c("FLT3_ITD", "DNMT3A_mut", "IDH1_mut", "IDH2_mut", "KMT2A_r")) {
    idx_st <- which(sub_md[[st]] == 1L)
    idx_m <- idx_st[is_malig[idx_st]]
    idx_n <- idx_st[is_norm[idx_st]]
    if (length(idx_m) >= 30) {
      mvn_list[[paste(rf, st, sep = "__")]] <- data.table(
        study = rf, subtype = st, gene = avail_genes,
        n_malig_cells = length(idx_m), tot_umi_malig = sum(tot_umi[idx_m]),
        sum_umi_malig = as.numeric(Matrix::rowSums(sub_counts[, idx_m, drop = FALSE])),
        det_malig = as.numeric(Matrix::rowSums(sub_counts[, idx_m, drop = FALSE] > 0)),
        n_norm_cells = length(idx_n), tot_umi_norm = if (length(idx_n) >= 10) sum(tot_umi[idx_n]) else 0,
        sum_umi_norm = if (length(idx_n) >= 10) as.numeric(Matrix::rowSums(sub_counts[, idx_n, drop = FALSE])) else rep(0, length(avail_genes)),
        det_norm = if (length(idx_n) >= 10) as.numeric(Matrix::rowSums(sub_counts[, idx_n, drop = FALSE] > 0)) else rep(0, length(avail_genes))
      )
    }
  }

  # 2) Malignant-only patient pseudobulk
  for (sid in unique(sub_md$SampleID_Unique)) {
    idx_s <- which(sub_md$SampleID_Unique == sid & is_malig)
    if (length(idx_s) < 50) next
    s_tot <- sum(tot_umi[idx_s])
    cpm_vec <- log2((as.numeric(Matrix::rowSums(sub_counts[, idx_s, drop = FALSE])) / s_tot) * 1e6 + 1)
    names(cpm_vec) <- avail_genes
    pb_malig_list[[sid]] <- cpm_vec
    fr <- sub_md[idx_s[1], ]
    pb_meta_list[[sid]] <- data.table(
      SampleID_Unique = sid, Study = as.character(fr$Study), PatientID = as.character(fr$PatientID),
      n_malig_cells = length(idx_s),
      FLT3_ITD = fr$FLT3_ITD, DNMT3A_mut = fr$DNMT3A_mut, IDH1_mut = fr$IDH1_mut, IDH2_mut = fr$IDH2_mut, KMT2A_r = fr$KMT2A_r,
      NPM1_mut = fr$NPM1_mut, TP53_mut = fr$TP53_mut, CBFB_MYH11 = fr$CBFB_MYH11, RUNX1_RUNX1T1 = fr$RUNX1_RUNX1T1
    )
  }

  # 3) Within-Patient, Within-Cell-State Metacell & SC correlations for the 6 NEW targets
  set.seed(42)
  for (tk in new_tasks) {
    st <- tk$subtype; drv <- tk$driver
    if (!(drv %in% avail_genes)) next
    idx_stm <- which(sub_md[[st]] == 1L & is_malig)
    if (length(idx_stm) < 120) next
    grp_key <- paste(sub_md$SampleID_Unique[idx_stm], sub_md$predicted_CellType_Broad[idx_stm], sep = "||")
    gc_tab <- table(grp_key)
    vgrps <- names(gc_tab[gc_tab >= 120])
    for (gk in vgrps) {
      idx_g <- idx_stm[grp_key == gk]
      pt <- sub_md$predicted_Pseudotime[idx_g]
      ord <- if (!all(is.na(pt))) order(replace(pt, is.na(pt), median(pt, na.rm = TRUE))) else sample.int(length(idx_g))
      idx_ord <- idx_g[ord]
      n_mc <- floor(length(idx_g) / 20)
      idx_use <- idx_ord[seq_len(n_mc * 20)]
      mc_ids <- rep(seq_len(n_mc), each = 20)
      mat_g <- sub_counts[, idx_use, drop = FALSE]
      umi_g <- tot_umi[idx_use]
      M_ind <- sparseMatrix(i = seq_along(mc_ids), j = mc_ids, x = 1, dims = c(length(mc_ids), n_mc))
      mc_logcpm <- log2(t(t(as.matrix(mat_g %*% M_ind)) / pmax(as.numeric(umi_g %*% M_ind), 1)) * 1e6 + 1)
      y_mc <- mc_logcpm[drv, ]
      if (sd(y_mc) < 1e-6) next
      keep_g <- which(apply(mc_logcpm, 1, sd) > 1e-6 & rownames(mc_logcpm) != drv)
      if (length(keep_g) == 0) next
      rho_mc <- apply(mc_logcpm[keep_g, , drop = FALSE], 1, function(x) suppressWarnings(cor(x, y_mc, method = "spearman")))
      # Library-size adjusted single-cell Pearson
      sc_norm <- log1p(t(t(as.matrix(mat_g)) / pmax(umi_g, 1)) * 1e4)
      z_u <- scale(log1p(umi_g))[, 1]
      y_r <- residuals(lm(sc_norm[drv, ] ~ z_u))
      y_r <- y_r - mean(y_r)
      X_sc <- sc_norm[keep_g, , drop = FALSE]
      X_res <- X_sc - outer(as.numeric(X_sc %*% z_u) / sum(z_u^2), z_u)
      X_res <- sweep(X_res, 1, rowMeans(X_res))
      denom <- sqrt(rowSums(X_res^2) * sum(y_r^2))
      r_sc <- ifelse(denom > 1e-8, as.numeric(X_res %*% y_r) / denom, NA_real_)
      det_f <- rowMeans(as.matrix(mat_g[keep_g, , drop = FALSE]) > 0)
      parts <- strsplit(gk, "\\|\\|")[[1]]
      ws_list[[paste(rf, st, drv, gk, sep = "__")]] <- data.table(
        study = rf, subtype = st, driver_gene = drv, sample_id = parts[1], cell_type = parts[2],
        n_cells = length(idx_g), n_metacells = n_mc,
        gene = rownames(mc_logcpm)[keep_g], det_frac = as.numeric(det_f),
        rho_metacell = as.numeric(rho_mc), r_sc_libadj = as.numeric(r_sc)
      )
    }
  }

  # 4) Deep Dive 1 (NPM1-mut): NEAT1 vs NPM1/GAS5/RPL5 across Differentiation_State & Quiescence/Cycling AUCs!
  idx_npm <- which(sub_md$NPM1_mut == 1L & is_malig)
  if (length(idx_npm) >= 100 && all(c("NEAT1", "NPM1") %in% avail_genes)) {
    k_g <- intersect(c("NEAT1", "MALAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "RPL5", "NCL", "HOXA9", "MEIS1", "BCL2", "MCL1"), avail_genes)
    mat_n <- log1p(t(t(as.matrix(sub_counts[k_g, idx_npm, drop = FALSE])) / pmax(tot_umi[idx_npm], 1)) * 1e4)
    # Summarize by (SampleID_Unique, Differentiation_State) AND compute per-patient single-cell correlations with LSPC_Quiescent_AUC, LSPC_Cycle_Top100_AUC, Mono_like_Top100_AUC, predicted_Pseudotime
    dt_n <- data.table(
      study = rf,
      sample_id = sub_md$SampleID_Unique[idx_npm],
      FLT3_ITD = sub_md$FLT3_ITD[idx_npm],
      DNMT3A_mut = sub_md$DNMT3A_mut[idx_npm],
      diff_state = as.character(sub_md$Differentiation_State[idx_npm]),
      pseudotime = as.numeric(sub_md$predicted_Pseudotime[idx_npm]),
      LSPC_Quiescent = as.numeric(sub_md$LSPC_Quiescent_AUC[idx_npm]),
      LSPC_Cycle = as.numeric(sub_md$LSPC_Cycle_Top100_AUC[idx_npm]),
      LSPC_Primed = as.numeric(sub_md$LSPC_Primed_Top100_AUC[idx_npm]),
      GMP_like = as.numeric(sub_md$GMP_like_Top100_AUC[idx_npm]),
      Mono_like = as.numeric(sub_md$Mono_like_Top100_AUC[idx_npm]),
      NEAT1 = as.numeric(mat_n["NEAT1", ]),
      NPM1 = as.numeric(mat_n["NPM1", ]),
      MALAT1 = if ("MALAT1" %in% k_g) as.numeric(mat_n["MALAT1", ]) else NA_real_,
      GAS5 = if ("GAS5" %in% k_g) as.numeric(mat_n["GAS5", ]) else NA_real_,
      SNHG6 = if ("SNHG6" %in% k_g) as.numeric(mat_n["SNHG6", ]) else NA_real_,
      RPL5 = if ("RPL5" %in% k_g) as.numeric(mat_n["RPL5", ]) else NA_real_,
      HOXA9 = if ("HOXA9" %in% k_g) as.numeric(mat_n["HOXA9", ]) else NA_real_
    )
    dt_n[, NEAT1_minus_NPM1 := scale(NEAT1)[, 1] - scale(NPM1)[, 1], by = sample_id]
    # Summary by diff_state per patient
    st_sum <- dt_n[, .(
      n_cells = .N,
      mean_NEAT1 = mean(NEAT1), mean_NPM1 = mean(NPM1),
      mean_GAS5 = mean(GAS5, na.rm = TRUE), mean_RPL5 = mean(RPL5, na.rm = TRUE),
      mean_LSPC_Quiescent = mean(LSPC_Quiescent, na.rm = TRUE),
      mean_LSPC_Cycle = mean(LSPC_Cycle, na.rm = TRUE),
      mean_Mono = mean(Mono_like, na.rm = TRUE),
      cor_NEAT1_Quiesc = suppressWarnings(cor(NEAT1, LSPC_Quiescent, use = "complete.obs")),
      cor_NEAT1_Cycle  = suppressWarnings(cor(NEAT1, LSPC_Cycle, use = "complete.obs")),
      cor_NEAT1_Mono   = suppressWarnings(cor(NEAT1, Mono_like, use = "complete.obs")),
      cor_NPM1_Quiesc  = suppressWarnings(cor(NPM1, LSPC_Quiescent, use = "complete.obs")),
      cor_NPM1_Cycle   = suppressWarnings(cor(NPM1, LSPC_Cycle, use = "complete.obs")),
      cor_NPM1_Mono    = suppressWarnings(cor(NPM1, Mono_like, use = "complete.obs")),
      cor_NEAT1_NPM1   = suppressWarnings(cor(NEAT1, NPM1, use = "complete.obs"))
    ), by = .(study, sample_id, FLT3_ITD, DNMT3A_mut, diff_state)]
    npm1_neat1_state_list[[rf]] <- st_sum
  }

  # 5) Deep Dive 2 (CBF-AML): Differentiation-state & pseudotime dissection for RUNX1-RUNX1T1 & CBFB-MYH11
  for (st_cbf in c("RUNX1_RUNX1T1", "CBFB_MYH11")) {
    idx_c <- which(sub_md[[st_cbf]] == 1L & is_malig)
    if (length(idx_c) < 100) next
    k_c <- intersect(c("RUNX1", "RUNX1T1", "CBFB", "MYH11", "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "CASC15", "PROSER2-AS1", "HOXA10-AS", "HOXA9", "MEIS1", "FGD5-AS1"), avail_genes)
    mat_c <- log1p(t(t(as.matrix(sub_counts[k_c, idx_c, drop = FALSE])) / pmax(tot_umi[idx_c], 1)) * 1e4)
    dt_c <- data.table(
      study = rf, subtype = st_cbf,
      sample_id = sub_md$SampleID_Unique[idx_c],
      diff_state = as.character(sub_md$Differentiation_State[idx_c]),
      pseudotime = as.numeric(sub_md$predicted_Pseudotime[idx_c]),
      LSPC_Quiescent = as.numeric(sub_md$LSPC_Quiescent_AUC[idx_c]),
      LSPC_Cycle = as.numeric(sub_md$LSPC_Cycle_Top100_AUC[idx_c])
    )
    for (g in k_c) dt_c[[g]] <- as.numeric(mat_c[g, ])
    cs_sum <- dt_c[, c(list(n_cells = .N, mean_pt = mean(pseudotime, na.rm = TRUE), mean_Quiesc = mean(LSPC_Quiescent, na.rm = TRUE), mean_Cycle = mean(LSPC_Cycle, na.rm = TRUE)),
                       lapply(.SD, mean, na.rm = TRUE)), by = .(study, subtype, sample_id, diff_state), .SDcols = k_c]
    cbf_sc_state_list[[paste(rf, st_cbf, sep = "__")]] <- cs_sum
  }
}

# Save expanded SC outputs
mvn_agg <- rbindlist(mvn_list, fill = TRUE)[, .(
  n_studies = uniqueN(study), n_malig_cells = sum(n_malig_cells), n_norm_cells = sum(n_norm_cells),
  cpm_malig = (sum(sum_umi_malig) / pmax(sum(tot_umi_malig), 1)) * 1e6,
  cpm_norm  = (sum(sum_umi_norm) / pmax(sum(tot_umi_norm), 1)) * 1e6,
  pct_det_malig = 100 * sum(det_malig) / pmax(sum(n_malig_cells), 1),
  pct_det_norm  = 100 * sum(det_norm) / pmax(sum(n_norm_cells), 1)
), by = .(subtype, gene)]
mvn_agg[, log2fc_malig_vs_norm := log2((cpm_malig + 0.5) / (cpm_norm + 0.5))]
fwrite(mvn_agg, "results/tables/10a_sc_expanded_malig_vs_norm.csv")

pb_meta <- rbindlist(pb_meta_list, fill = TRUE)
all_g <- sort(unique(unlist(lapply(pb_malig_list, names))))
pb_mat <- matrix(NA_real_, nrow = length(all_g), ncol = length(pb_malig_list), dimnames = list(all_g, names(pb_malig_list)))
for (sid in names(pb_malig_list)) pb_mat[names(pb_malig_list[[sid]]), sid] <- pb_malig_list[[sid]]

pb_cor_rows <- list()
for (tk in new_tasks) {
  st <- tk$subtype; drv <- tk$driver
  sub_m <- pb_meta[get(st) == 1L]
  if (nrow(sub_m) < 4 || !(drv %in% rownames(pb_mat))) next
  y <- as.numeric(pb_mat[drv, sub_m$SampleID_Unique])
  for (g in rownames(pb_mat)) {
    if (g == drv) next
    x <- as.numeric(pb_mat[g, sub_m$SampleID_Unique])
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 4 || sd(x[ok]) < 1e-6 || sd(y[ok]) < 1e-6) next
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    pb_cor_rows[[paste(st, drv, g, sep = "__")]] <- data.table(
      subtype = st, driver_gene = drv, gene = g, n_patients = sum(ok),
      sc_pb_rho_raw = as.numeric(ct$estimate), sc_pb_p_raw = as.numeric(ct$p.value)
    )
  }
}
fwrite(rbindlist(pb_cor_rows, fill = TRUE), "results/tables/10b_sc_expanded_pseudobulk_cor.csv")

ws_raw <- rbindlist(ws_list, fill = TRUE)
ws_agg <- ws_raw[is.finite(rho_metacell), .(
  n_units = .N, n_patients = uniqueN(sample_id), total_cells = sum(n_cells),
  mean_det_frac = mean(det_frac, na.rm = TRUE),
  median_rho_metacell = median(rho_metacell, na.rm = TRUE),
  mean_rho_metacell = mean(rho_metacell, na.rm = TRUE),
  median_r_sc_libadj = median(r_sc_libadj, na.rm = TRUE),
  wilcox_p_metacell = if (.N >= 5) suppressWarnings(wilcox.test(rho_metacell, mu = 0)$p.value) else NA_real_
), by = .(subtype, driver_gene, gene)]
fwrite(ws_agg, "results/tables/10c_sc_expanded_within_state_summary.csv")

npm1_neat1_dt <- rbindlist(npm1_neat1_state_list, fill = TRUE)
fwrite(npm1_neat1_dt, "results/tables/10d_sc_npm1_neat1_state_dissection.csv")
cbf_sc_dt <- rbindlist(cbf_sc_state_list, fill = TRUE)
fwrite(cbf_sc_dt, "results/tables/10e_sc_cbf_state_dissection.csv")

cat("\n=== Preview: KMT2A_r -> HOXA9 & MEIS1 (Cis Benchmark!) Within-State SC Results ===\n")
print(ws_agg[subtype == "KMT2A_r" & driver_gene == "HOXA9" & gene %in% c("HOXA10", "HOXA7", "HOXA5", "MEIS1", "HOXA-AS3", "HOXA-AS2", "HOXA10-AS", "HOTAIRM1", "HOTTIP", "HOTAIR", "LINC00649", "MBNL1-AS1", "NEAT1", "MALAT1")][order(-abs(median_rho_metacell))])
print(ws_agg[subtype == "KMT2A_r" & driver_gene == "MEIS1" & gene %in% c("HOXA9", "PBX3", "MEIS1-AS3", "MEIS1-AS2", "MBNL1-AS1", "RPS6KA2-AS1", "NEAT1", "MALAT1")][order(-abs(median_rho_metacell))])

cat("\n=== Preview: NPM1-mut Single-Cell NEAT1 vs NPM1 Cell-State & Quiescence/Cycling Correlations ===\n")
print(npm1_neat1_dt[n_cells >= 50, .(
  n_units = .N,
  med_NEAT1 = round(median(mean_NEAT1), 3),
  med_NPM1  = round(median(mean_NPM1), 3),
  med_cor_NEAT1_Quiesc = round(median(cor_NEAT1_Quiesc, na.rm = TRUE), 3),
  med_cor_NEAT1_Cycle  = round(median(cor_NEAT1_Cycle, na.rm = TRUE), 3),
  med_cor_NPM1_Quiesc  = round(median(cor_NPM1_Quiesc, na.rm = TRUE), 3),
  med_cor_NPM1_Cycle   = round(median(cor_NPM1_Cycle, na.rm = TRUE), 3),
  med_cor_NEAT1_NPM1   = round(median(cor_NEAT1_NPM1, na.rm = TRUE), 3)
), by = diff_state][order(-n_units)])

cat("\n=== EXPANDED SINGLE-CELL VALIDATION & DEEP-DIVE DISSECTION COMPLETE ===\n")
