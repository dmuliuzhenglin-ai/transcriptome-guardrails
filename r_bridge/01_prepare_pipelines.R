# ============================================================
# 01_prepare_pipelines.R
# Plan C closed-loop bridge, R side (step 1).
# Reuses the exact preprocessing and 25 leave-one-out logic of audit
# script 71_bootstrap.R, but exports per-pipeline FULL DEG tables and a
# symbol-level expression matrix for the Python B1/B3 closed-loop.
# Runtime: R 4.4.3 + Bioconductor (limma, hgu133plus2.db, AnnotationDbi).
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(limma)
  library(hgu133plus2.db); library(AnnotationDbi)
})

AUDIT_ROOT <- "D:/癫痫_复现审计"
GD  <- file.path(AUDIT_ROOT, "data/geo")
OUT <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-12_PlanC_Guardrails_First/code/intermediate"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "pipeline_deg"), showWarnings = FALSE)
set.seed(20261208)

# ---- load + preprocess (identical to audit 71/50) ----
ex <- fread(file.path(GD, "GSE32534_expr.csv"), encoding = "UTF-8")
probe <- ex[[1]]; mat <- as.matrix(ex[, -1]); rownames(mat) <- probe
mat[mat <= 0] <- NA
mat <- mat[rowMeans(is.na(mat)) < 0.5, ]
mat <- normalizeBetweenArrays(mat, method = "quantile")

meta <- fread(file.path(GD, "GSE32534_meta.csv"), encoding = "UTF-8")
meta <- meta[match(colnames(mat), meta$sample)]
keep <- !is.na(meta$group)
mat  <- mat[, keep]; meta <- meta[keep]
grp  <- factor(meta$group[keep], levels = c("control", "epilepsy"))
cat("matrix", nrow(mat), "probes x", ncol(mat), "samples\n")

# ---- probe -> symbol map (matrix probes only) ----
mp <- as.data.table(AnnotationDbi::select(
        hgu133plus2.db,
        keys = AnnotationDbi::keys(hgu133plus2.db, keytype = "PROBEID"),
        columns = "SYMBOL", keytype = "PROBEID"))
setnames(mp, c("PROBEID", "SYMBOL"), c("probe", "sym"))
mp <- unique(mp[!is.na(sym) & sym != ""])
pmap <- data.table(probe = rownames(mat))[mp, on = "probe", nomatch = 0]
fwrite(pmap, file.path(OUT, "probe_symbol_map.csv"))

# ---- symbol-level expression: average probes mapping to same symbol ----
sample_cols <- colnames(mat)
dt_expr <- as.data.table(mat, keep.rownames = "probe")
dt_expr <- merge(dt_expr, pmap[, .(probe, sym)], by = "probe")
expr_sym <- dt_expr[, lapply(.SD, mean), by = sym, .SDcols = sample_cols]
setorder(expr_sym, sym)
fwrite(expr_sym, file.path(OUT, "expr_symbol.csv"))

# ---- 25 leave-one-out 4v4 pipelines (limma), save full DEG ----
g1 <- which(grp == "control"); g2 <- which(grp == "epilepsy")
combos <- expand.grid(a = seq_along(g1), b = seq_along(g2))
man <- list(); deg_sets <- vector("list", nrow(combos))
for (b in seq_len(nrow(combos))) {
  pid <- sprintf("p%02d", b)
  keep_cols <- c(g1[-combos$a[b]], g2[-combos$b[b]])
  mm <- mat[, keep_cols]
  gg <- factor(c(rep("control", length(g1) - 1), rep("epilepsy", length(g2) - 1)),
               levels = c("control", "epilepsy"))
  fit <- eBayes(lmFit(mm, model.matrix(~gg)))
  tt  <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  deg <- data.table(probe = rownames(tt), logFC = tt$logFC, P = tt$P.Value)
  deg <- merge(deg, pmap[, .(probe, sym)], by = "probe", all.x = TRUE)
  setorder(deg, P)
  fwrite(deg, file.path(OUT, "pipeline_deg", paste0(pid, "_deg.csv")))
  sel <- deg[P < 0.05]
  sym_sel <- unique(sel$sym)
  deg_sets[[b]] <- na.omit(sym_sel)
  man[[b]] <- data.table(
    pipeline_id = pid,
    dropped_control = colnames(mat)[g1[combos$a[b]]],
    dropped_epilepsy = colnames(mat)[g2[combos$b[b]]],
    n_samples = ncol(mm),
    n_deg_probe = nrow(sel),
    n_deg_symbol = length(na.omit(sym_sel)))
}
man <- rbindlist(man)
fwrite(man, file.path(OUT, "pipeline_manifest.csv"))

# ---- reproduce audit 71 aggregate as a cross-check ----
allg <- unique(unlist(deg_sets))
f <- sapply(deg_sets, function(g) allg %in% g)
freq <- rowMeans(f)
chk <- data.table(
  n_subsample   = length(deg_sets),
  n_genes_union = length(allg),
  deg_median    = as.integer(median(man$n_deg_symbol)),
  deg_min       = min(man$n_deg_symbol),
  deg_max       = max(man$n_deg_symbol),
  n_freq100     = sum(freq == 1),
  n_freq80      = sum(freq >= 0.8),
  frac_freq80   = round(sum(freq >= 0.8) / length(allg), 4))
fwrite(chk, file.path(OUT, "bootstrap_summary_check.csv"))
print(chk)
cat("R bridge done. Outputs in", OUT, "\n")
