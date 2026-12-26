Sys.setenv(http_proxy = "http://127.0.0.1:7897",
           https_proxy = "http://127.0.0.1:7897",
           all_proxy = "http://127.0.0.1:7897")
suppressMessages({
  library(GEOquery)
  library(hgu133plus2.db)
})
out_dir <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-13_GigaScience_Revision/audit_rebuild/output"

# --- GPL570 via annotation package ---
gpl570 <- AnnotationDbi::select(hgu133plus2.db,
                                keys = keys(hgu133plus2.db, keytype = "PROBEID"),
                                columns = c("SYMBOL"), keytype = "PROBEID")
gpl570 <- gpl570[!is.na(gpl570$SYMBOL) & gpl570$SYMBOL != "", ]
cat("GPL570 probe->symbol rows:", nrow(gpl570), " unique symbols:", length(unique(gpl570$SYMBOL)), "\n")
write.csv(gpl570, file.path(out_dir, "map_GPL570.csv"), row.names = FALSE)

# --- GPL10558 via platform table (download through proxy) ---
gpl <- getGEO("GPL10558")
tb <- Table(gpl)
cat("\nGPL10558 table columns:\n"); print(colnames(tb))
sym_col <- grep("symbol", colnames(tb), value = TRUE, ignore.case = TRUE)
cat("candidate symbol columns:", paste(sym_col, collapse = ", "), "\n")
id_col <- colnames(tb)[1]
# choose the column that looks like a gene symbol (single symbols, space/comma separated possible)
chosen <- sym_col[1]
# split multi-mappings, keep first token per platform convention
syms <- trimws(split_on <- tb[[chosen]])
syms_first <- sapply(strsplit(syms, "[,;]|\\s+"), function(x) x[x != ""][1])
map10558 <- data.frame(ID = tb[[id_col]], SYMBOL = syms_first, stringsAsFactors = FALSE)
map10558 <- map10558[!is.na(map10558$SYMBOL) & map10558$SYMBOL != "", ]
cat("GPL10558 probe->symbol rows:", nrow(map10558), " unique symbols:", length(unique(map10558$SYMBOL)), "\n")
write.csv(map10558, file.path(out_dir, "map_GPL10558.csv"), row.names = FALSE)
