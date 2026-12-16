suppressPackageStartupMessages({
  library(data.table)
})

cat("=== 1. Inspecting Clinseq_AML KI_geneExpression.rds ===\n")
ki <- readRDS("C:/omics_data_repos/Clinseq_AML/测序数据/KI_geneExpression.rds")
cat("Class:", paste(class(ki), collapse=", "), "Dim:", paste(dim(ki), collapse=" x "), "\n")
if (is.matrix(ki) || is.data.frame(ki)) {
  cat("Row names[:10]:", paste(head(rownames(ki), 10), collapse=", "), "\n")
  cat("Col names[:10]:", paste(head(colnames(ki), 10), collapse=", "), "\n")
  keys <- c("NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "HOXA10-AS", "HOXA9", "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "FTX", "LINC00649", "BCL2", "MCL1",
            "ENSG00000245532", "ENSG00000251562", "ENSG00000234741", "ENSG00000181163", "ENSG00000141510", "ENSG00000254369")
  hit_r <- intersect(keys, sub("\\..*", "", rownames(ki)))
  hit_c <- intersect(keys, sub("\\..*", "", colnames(ki)))
  cat("Key hits in rows:", paste(hit_r, collapse=", "), "\n")
  cat("Key hits in cols:", paste(hit_c, collapse=", "), "\n")
}

cat("\n=== 2. Inspecting AML_StateSpace_2025 NPM1 survival & metadata ===\n")
ss_dir <- "C:/omics_data_repos/AML_StateSpace_2025/非测序数据/原文及配套资料/repository/R/data"
for (fn in c("NPM1_survival_data_Beat-AML2.csv", "NPM1_survival_data_TCGA.csv", "NPM1_survival_data_Clinseq.csv", "NPM1_survival_data_Lund.csv")) {
  d <- fread(file.path(ss_dir, fn))
  cat(sprintf("  %s: n=%d, NPM1group=%s\n", fn, nrow(d), paste(capture.output(print(table(d$NPM1group))), collapse=" ")))
}
sc_meta <- fread(file.path(ss_dir, "SingleCell_Metadata.csv.gz"), nrows = 5)
cat("SingleCell_Metadata cols:", paste(names(sc_meta), collapse=", "), "\n")
