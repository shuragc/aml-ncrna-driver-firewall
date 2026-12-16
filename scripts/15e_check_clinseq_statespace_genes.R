suppressPackageStartupMessages({
  library(Biobase)
  library(data.table)
})

cat("=== 1. Clinseq_AML KI_geneExpression.rds ===\n")
ki <- readRDS("C:/omics_data_repos/Clinseq_AML/测序数据/KI_geneExpression.rds")
ex <- exprs(ki)
fd <- fData(ki)
pd <- pData(ki)
cat("exprs dim:", paste(dim(ex), collapse=" x "), "\n")
cat("rownames[:10]:", paste(head(rownames(ex), 10), collapse=", "), "\n")
cat("colnames[:10]:", paste(head(colnames(ex), 10), collapse=", "), "\n")
cat("fData cols:", paste(names(fd), collapse=", "), "\n")
cat("pData cols:", paste(names(pd), collapse=", "), "\n")
keys <- c("NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "HOXA10-AS", "HOXA9", "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "FTX", "LINC00649", "BCL2", "MCL1",
          "ENSG00000245532", "ENSG00000251562", "ENSG00000234741", "ENSG00000181163", "ENSG00000141510", "ENSG00000254369")
r_clean <- sub("\\..*", "", rownames(ex))
cat("Direct row hits:", paste(intersect(keys, r_clean), collapse=", "), "\n")
if (ncol(fd) > 0) {
  for (cn in names(fd)) {
    v <- intersect(keys, as.character(fd[[cn]]))
    if (length(v) > 0) cat(sprintf("  fData$%s hits (%d): %s\n", cn, length(v), paste(v, collapse=", ")))
  }
}

cat("\n=== 2. AML_StateSpace_2025 h5 inspection ===\n")
h5_files <- list.files("C:/omics_data_repos/AML_StateSpace_2025/测序数据", pattern = "\\.h5$", full.names = TRUE)
cat("Number of .h5 scRNA-seq files:", length(h5_files), "\n")
cat("Sample .h5 basenames[:10]:", paste(head(basename(h5_files), 10), collapse=", "), "\n")
if (requireNamespace("Seurat", quietly = TRUE) && requireNamespace("hdf5r", quietly = TRUE)) {
  m <- Seurat::Read10X_h5(h5_files[1])
  if (is.list(m)) {
    cat("10X h5 assays:", paste(names(m), collapse=", "), "\n")
    for (nm in names(m)) {
      cat(sprintf("  assay '%s': %d x %d\n", nm, nrow(m[[nm]]), ncol(m[[nm]])))
      if (nm == "Gene Expression") {
        cat("    Key genes in h5:", paste(intersect(keys, rownames(m[[nm]])), collapse=", "), "\n")
      } else {
        cat("    ADT proteins[:20]:", paste(head(rownames(m[[nm]]), 20), collapse=", "), "\n")
      }
    }
  } else {
    cat("Single matrix h5:", nrow(m), "x", ncol(m), "\n")
    cat("  Key genes in h5:", paste(intersect(keys, rownames(m)), collapse=", "), "\n")
  }
} else {
  cat("hdf5r available:", requireNamespace("hdf5r", quietly = TRUE), "\n")
}
