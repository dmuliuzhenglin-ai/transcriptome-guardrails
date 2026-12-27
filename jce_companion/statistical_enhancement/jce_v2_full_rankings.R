# JCE v2: export genome-wide differential-expression rankings.
# Reuses the exact contrast definitions and fit functions from 04_build_150.R,
# but saves one full probe-level result per contrast x engine (15 fits) instead
# of only thresholded DEG symbols.  Threshold/FC grids are not re-run here.
suppressMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(edgeR); library(DESeq2)
})

base <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-13_GigaScience_Revision/audit_rebuild"
out_dir <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-27_JCE_Final/JCE_Submission_Package_HOLD/05_Statistical_Enhancement/full_rankings"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

map570 <- read.csv(file.path(base, "output", "map_GPL570.csv"), stringsAsFactors = FALSE)
map10558 <- read.csv(file.path(base, "output", "map_GPL10558.csv"), stringsAsFactors = FALSE)

e32 <- getGEO(filename = file.path(base, "data", "GSE32534_series_matrix.txt.gz"), getGPL = FALSE)
e16 <- getGEO(filename = file.path(base, "data", "GSE16969_series_matrix.txt.gz"), getGPL = FALSE)
e14 <- getGEO(filename = file.path(base, "data", "GSE143272_series_matrix.txt.gz"), getGPL = FALSE)

pd32 <- pData(e32); st32 <- trimws(sub(".*: ", "", pd32$characteristics_ch1.2))
pd16 <- pData(e16); dis16 <- trimws(sub(".*: ", "", pd16$characteristics_ch1.1))
pd14 <- pData(e14); tr14 <- trimws(sub(".*: ", "", pd14$characteristics_ch1.3))
is_rep <- grepl("Replicate", pd14$title)
ctrl14 <- (tr14 == "-") & !is_rep
naive14 <- tr14 == "Drug-naïve"
treat14 <- tr14 %in% c("Valproate", "Carbamazepine", "Phenytoin")

contrasts <- list(
  C1 = list(dataset = "GSE32534", eset = e32, pmap = map570,
            case = st32 == "epilepsy", ctrl = st32 == "no epilepsy"),
  C2 = list(dataset = "GSE16969", eset = e16, pmap = map570,
            case = dis16 == "tuberous sclerosis complex", ctrl = dis16 == "unaffected"),
  C3 = list(dataset = "GSE143272", eset = e14, pmap = map10558,
            case = naive14, ctrl = ctrl14),
  C4 = list(dataset = "GSE143272", eset = e14, pmap = map10558,
            case = treat14, ctrl = ctrl14),
  C5 = list(dataset = "GSE143272", eset = e14, pmap = map10558,
            case = treat14, ctrl = naive14)
)

fit_limma <- function(mat, grp) {
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(mat, design))
  tt <- topTable(fit, coef = 2, number = Inf, adjust = "BH", sort.by = "none")
  data.frame(probe = rownames(mat), logFC = tt$logFC, P = tt$P.Value, adj = tt$adj.P.Val)
}
fit_edgeR <- function(mat, grp) {
  counts <- round(2 ^ mat); storage.mode(counts) <- "integer"
  y <- DGEList(counts = counts, group = grp)
  keep <- filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, model.matrix(~ grp))
  et <- exactTest(y)
  tt <- topTags(et, n = Inf, sort.by = "none")$table
  data.frame(probe = rownames(tt), logFC = tt$logFC, P = tt$PValue, adj = tt$FDR)
}
fit_deseq2 <- function(mat, grp) {
  counts <- round(2 ^ mat); storage.mode(counts) <- "integer"
  dds <- DESeqDataSetFromMatrix(counts, data.frame(grp), ~ grp)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = c("grp", levels(grp)[2], levels(grp)[1]))
  data.frame(probe = rownames(mat), logFC = r$log2FoldChange, P = r$pvalue, adj = r$padj)
}
engines <- list(limma = fit_limma, edgeR = fit_edgeR, DESeq2 = fit_deseq2)

manifest <- list()
for (cid in names(contrasts)) {
  cc <- contrasts[[cid]]
  keep_cols <- which(cc$case | cc$ctrl)
  mat <- exprs(cc$eset)[, keep_cols, drop = FALSE]
  grp <- factor(ifelse((cc$case | cc$ctrl)[keep_cols] & cc$case[keep_cols], "case", "ctrl"),
                levels = c("ctrl", "case"))
  pmap <- cc$pmap; colnames(pmap) <- c("probe", "symbol")
  for (eng in names(engines)) {
    cat("Fitting", cid, eng, "\n")
    res <- tryCatch(engines[[eng]](mat, grp), error = function(e) {
      cat("FIT ERROR", cid, eng, conditionMessage(e), "\n"); NULL })
    if (is.null(res)) next
    res$symbol <- pmap$symbol[match(res$probe, pmap$probe)]
    res$contrast <- cid; res$dataset <- cc$dataset; res$engine <- eng
    res$n_case <- sum(grp == "case"); res$n_ctrl <- sum(grp == "ctrl")
    fn <- file.path(out_dir, paste0(cid, "_", eng, "_full.csv"))
    write.csv(res, fn, row.names = FALSE)
    manifest[[length(manifest) + 1]] <- data.frame(
      contrast = cid, dataset = cc$dataset, engine = eng,
      rows = nrow(res), n_case = sum(grp == "case"), n_ctrl = sum(grp == "ctrl"),
      file = basename(fn))
  }
}
write.csv(do.call(rbind, manifest), file.path(out_dir, "_manifest.csv"), row.names = FALSE)
cat("DONE", length(manifest), "rank files\n")
