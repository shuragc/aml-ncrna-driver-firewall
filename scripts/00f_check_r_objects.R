suppressPackageStartupMessages({
  library(Seurat)
})

cat("=== 1. Check TCGA.rda ===\n")
e <- new.env()
load("D:/onedrive/03-仓储/09_大件/TCGA_LAML/测序数据/TCGA/TCGA.rda", envir = e)
cat("TCGA.rda objects:", paste(ls(e), collapse = ", "), "\n")
for (nm in ls(e)) {
  o <- get(nm, envir = e)
  cat(" ", nm, "class:", paste(class(o), collapse = "/"), "dim:", paste(dim(o), collapse = "x"), "\n")
  if (inherits(o, "SummarizedExperiment")) {
    cat("   assays:", paste(SummarizedExperiment::assayNames(o), collapse = ", "), "\n")
    cat("   colnames head:", paste(head(colnames(o), 3), collapse = ", "), "\n")
    cat("   rowData cols:", paste(colnames(SummarizedExperiment::rowData(o)), collapse = ", "), "\n")
  }
}

cat("\n=== 2. Check Zeng_2025 RDS readability ===\n")
rds_files <- c(
  "scAML_RodriguezMeira_2023_projected_cleaned.rds",
  "scAML_Mumme_2023_AML_projected_cleaned.rds",
  "scAML_Kuusanmaki_2023_projected_cleaned.rds",
  "scAML_Wang_2024_projected_cleaned.rds",
  "scAML_Naldini_2023_projected_cleaned.rds",
  "scAML_BeneytoCalabuig_2023_projected_cleaned.rds"
)
base_rds <- "D:/onedrive/03-仓储/09_大件/Zeng_2025_AML_21cohorts/测序数据"
for (rf in rds_files[1:3]) {
  p <- file.path(base_rds, rf)
  cat("Testing:", rf, "...\n")
  res <- tryCatch({
    obj <- readRDS(p)
    genes <- rownames(obj)
    key <- intersect(c("NPM1","TP53","CBFB","MYH11","RUNX1","RUNX1T1","LINC00649","HOTAIRM1","HOTTIP","MEG3","MALAT1","NEAT1","PVT1","MIR181A1HG","HOXA9"), genes)
    cat("  OK dim=", paste(dim(obj), collapse="x"), "assays=", paste(Assays(obj), collapse=","), "\n")
    cat("  meta cols:", paste(colnames(obj@meta.data), collapse=", "), "\n")
    cat("  key genes:", paste(key, collapse=", "), "\n")
    if ("Sample_ID" %in% colnames(obj@meta.data)) {
      cat("  unique Sample_ID:", length(unique(obj@meta.data$Sample_ID)), "head:", paste(head(unique(obj@meta.data$Sample_ID), 5), collapse=", "), "\n")
    }
    if ("predicted_CellType_Broad" %in% colnames(obj@meta.data)) {
      cat("  CellType_Broad:", paste(names(head(sort(table(obj@meta.data$predicted_CellType_Broad), decreasing=TRUE), 8)), collapse=", "), "\n")
    }
    rm(obj); gc()
    TRUE
  }, error = function(err) {
    cat("  ERROR:", conditionMessage(err), "\n")
    FALSE
  })
}
