# Parse locally downloaded series matrices; no network calls.
suppressMessages({
  library(GEOquery)
  library(Biobase)
})
data_dir <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-13_GigaScience_Revision/audit_rebuild/data"
files <- c(GSE32534 = "GSE32534_series_matrix.txt.gz",
           GSE16969 = "GSE16969_series_matrix.txt.gz",
           GSE143272 = "GSE143272_series_matrix.txt.gz")
for (nm in names(files)) {
  cat("\n================ ", nm, " ================\n")
  eset <- getGEO(filename = file.path(data_dir, files[[nm]]))
  cat("platform:", annotation(eset), "  samples:", ncol(eset), "  features:", nrow(eset), "\n")
  ex <- exprs(eset)
  cat("expr range:", round(min(ex, na.rm = TRUE), 2), "to", round(max(ex, na.rm = TRUE), 2),
      "  median:", round(median(ex, na.rm = TRUE), 2), "\n")
  pd <- pData(eset)
  cols <- grep("title|source_name|characteristic", colnames(pd), value = TRUE, ignore.case = TRUE)
  for (cc in cols) {
    vals <- unique(as.character(pd[[cc]]))
    cat("---", cc, " (", length(vals), "unique )\n")
    for (v in vals) cat("   ", v, "\n")
  }
}
