# Probe GEO metadata for the three audited series (no full GPL download, no suppl files)
options(timeout = 600)
suppressMessages({
  library(GEOquery)
  library(Biobase)
})
gse_ids <- c("GSE32534", "GSE16969", "GSE143272")
for (g in gse_ids) {
  cat("\n================ ", g, " ================\n")
  x <- tryCatch(getGEO(g, GSEMatrix = TRUE, getGPL = FALSE, AnnotGPL = FALSE),
                error = function(e) e)
  if (inherits(x, "error")) { cat("ERROR:", x$message, "\n"); next }
  eset <- x[[1]]
  cat("platform annotation:", annotation(eset), "\n")
  cat("n samples:", ncol(eset), " n features:", nrow(eset), "\n")
  pd <- pData(eset)
  show_cols <- grep("title|source_name|characteristic", colnames(pd), value = TRUE, ignore.case = TRUE)
  for (cc in show_cols) {
    vals <- unique(as.character(pd[[cc]]))
    cat("---", cc, " (", length(vals), "unique )\n")
    for (v in vals[seq_len(min(12, length(vals)))]) cat("   ", v, "\n")
  }
}
