# Rebuild the 150-pipeline controlled experiment, fully reproducible from local files.
# 5 contrasts x 3 engines (one fit each) x 2 significance rules x 5 log2FC thresholds = 150.
Sys.setenv(http_proxy = "http://127.0.0.1:7897",
           https_proxy = "http://127.0.0.1:7897",
           all_proxy = "http://127.0.0.1:7897")
suppressMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(edgeR); library(DESeq2)
})
base <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-13_GigaScience_Revision/audit_rebuild"
data_dir <- file.path(base, "data"); out_dir <- file.path(base, "output")
dir.create(file.path(out_dir, "pipeline_deg"), showWarnings = FALSE)

map570 <- read.csv(file.path(out_dir, "map_GPL570.csv"), stringsAsFactors = FALSE)
map10558 <- read.csv(file.path(out_dir, "map_GPL10558.csv"), stringsAsFactors = FALSE)

# ---- load series ----
e32 <- getGEO(filename = file.path(data_dir, "GSE32534_series_matrix.txt.gz"))
e16 <- getGEO(filename = file.path(data_dir, "GSE16969_series_matrix.txt.gz"))
e14 <- getGEO(filename = file.path(data_dir, "GSE143272_series_matrix.txt.gz"))

# ---- contrast definitions: list(eset, platform map, logical vectors case/control) ----
pd32 <- pData(e32); st32 <- trimws(sub(".*: ", "", pd32$characteristics_ch1.2))
pd16 <- pData(e16); dis16 <- trimws(sub(".*: ", "", pd16$characteristics_ch1.1))
pd14 <- pData(e14); tr14 <- trimws(sub(".*: ", "", pd14$characteristics_ch1.3))
is_rep <- grepl("Replicate", pd14$title)
ctrl14 <- (tr14 == "-") & !is_rep
naive14 <- tr14 == "Drug-naïve"
treat14 <- tr14 %in% c("Valproate", "Carbamazepine", "Phenytoin")

contrasts <- list(
  C1 = list(name = "GSE32534 epilepsy vs no epilepsy", eset = e32, pmap = map570,
            case = st32 == "epilepsy", ctrl = st32 == "no epilepsy"),
  C2 = list(name = "GSE16969 TSC vs unaffected", eset = e16, pmap = map570,
            case = dis16 == "tuberous sclerosis complex", ctrl = dis16 == "unaffected"),
  C3 = list(name = "GSE143272 drug-naive vs control", eset = e14, pmap = map10558,
            case = naive14, ctrl = ctrl14),
  C4 = list(name = "GSE143272 treated vs control", eset = e14, pmap = map10558,
            case = treat14, ctrl = ctrl14),
  C5 = list(name = "GSE143272 treated vs drug-naive", eset = e14, pmap = map10558,
            case = treat14, ctrl = naive14)
)

FC_THRESH <- c(0, 0.25, 0.5, 1, 1.5)

fit_limma <- function(mat, grp) {
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(mat, design))
  tt <- topTable(fit, coef = 2, number = Inf, adjust = "BH", sort.by = "none")
  data.frame(probe = rownames(mat), logFC = tt$logFC, P = tt$P.Value, adj = tt$adj.P.Val,
             row.names = NULL)
}
fit_edgeR <- function(mat, grp) {
  counts <- round(2 ^ mat)
  storage.mode(counts) <- "integer"
  y <- DGEList(counts = counts, group = grp)
  keep <- filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, model.matrix(~ grp))
  et <- exactTest(y)
  tt <- topTags(et, n = Inf, sort.by = "none")$table
  data.frame(probe = rownames(tt), logFC = tt$logFC, P = tt$PValue, adj = tt$FDR,
             row.names = NULL)
}
fit_deseq2 <- function(mat, grp) {
  counts <- round(2 ^ mat); storage.mode(counts) <- "integer"
  dds <- DESeqDataSetFromMatrix(counts, data.frame(grp), ~ grp)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = c("grp", levels(grp)[2], levels(grp)[1]))
  data.frame(probe = rownames(mat), logFC = r$log2FoldChange, P = r$pvalue, adj = r$padj,
             row.names = NULL)
}
engines <- list(limma = fit_limma, edgeR = fit_edgeR, DESeq2 = fit_deseq2)

summary_rows <- list(); long_rows <- list(); pid <- 0
for (cid in names(contrasts)) {
  cc <- contrasts[[cid]]
  keep_cols <- which(cc$case | cc$ctrl)
  mat <- exprs(cc$eset)[, keep_cols, drop = FALSE]
  grp <- factor(ifelse((cc$case | cc$ctrl)[keep_cols] & cc$case[keep_cols], "case", "ctrl"),
                levels = c("ctrl", "case"))
  pmap <- cc$pmap; colnames(pmap) <- c("probe", "symbol")
  for (eng in names(engines)) {
    res <- tryCatch(engines[[eng]](mat, grp), error = function(e) {
      cat("FIT ERROR", cid, eng, ":", conditionMessage(e), "\n"); NULL })
    if (is.null(res)) next
    for (rule in c("P", "adj")) {
      for (fct in FC_THRESH) {
        pid <- pid + 1
        pass <- (!is.na(res[[rule]])) & (res[[rule]] < 0.05) &
                (!is.na(res$logFC)) & (abs(res$logFC) >= fct)
        pids <- as.character(res$probe[pass])
        syms <- unique(pmap$symbol[match(pids, pmap$probe)])
        syms <- syms[!is.na(syms) & syms != ""]
        pipeline_id <- sprintf("P%03d", pid)
        summary_rows[[pid]] <- data.frame(pipeline_id, contrast = cid, contrast_name = cc$name,
                                         engine = eng, rule = if (rule == "P") "rawP" else "BH",
                                         fc = fct, n_deg = length(syms), stringsAsFactors = FALSE)
        long_rows[[pid]] <- if (length(syms))
          data.frame(pipeline_id, contrast = cid, engine = eng,
                     rule = if (rule == "P") "rawP" else "BH", fc = fct, symbol = syms,
                     stringsAsFactors = FALSE) else NULL
        write.csv(data.frame(symbol = syms),
                  file.path(out_dir, "pipeline_deg", paste0(pipeline_id, ".csv")), row.names = FALSE)
      }
    }
  }
}
summary_df <- do.call(rbind, summary_rows)
long_df <- do.call(rbind, long_rows)
write.csv(summary_df, file.path(out_dir, "pipeline_summary.csv"), row.names = FALSE)
write.csv(long_df, file.path(out_dir, "pipeline_deg_long.csv"), row.names = FALSE)
cat("pipelines built:", nrow(summary_df), " total long rows:", nrow(long_df), "\n")
print(table(summary_df$contrast, summary_df$engine))
print(summary_df[summary_df$pipeline_id %in% c("P001","P150"), ])
