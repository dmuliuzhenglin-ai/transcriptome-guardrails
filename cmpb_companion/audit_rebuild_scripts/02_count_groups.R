Sys.setenv(http_proxy = "http://127.0.0.1:7897",
           https_proxy = "http://127.0.0.1:7897",
           all_proxy = "http://127.0.0.1:7897")
suppressMessages({ library(GEOquery); library(Biobase) })
data_dir <- "C:/Users/19367/Desktop/小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究/2026-12-13_GigaScience_Revision/audit_rebuild/data"

# GSE16969 groups
e16 <- getGEO(filename = file.path(data_dir, "GSE16969_series_matrix.txt.gz"))
pd16 <- pData(e16)
cat("GSE16969 disease groups:\n"); print(table(trimws(sub(".*: ", "", pd16$characteristics_ch1.1))))
cat("GSE16969 source groups:\n"); print(table(trimws(pd16$source_name_ch1)))

# GSE143272 groups
e14 <- getGEO(filename = file.path(data_dir, "GSE143272_series_matrix.txt.gz"))
pd14 <- pData(e14)
treat <- trimws(sub(".*: ", "", pd14$characteristics_ch1.3))
cat("\nGSE143272 treatment groups:\n"); print(table(treat))
title_group <- trimws(gsub("-\\d+$| .*$", "", pd14$title))
title_group <- trimws(sub("-\\d+.*", "", pd14$title))
cat("\nGSE143272 title-prefix groups:\n"); print(table(title_group))
# replicate check
cat("\nReplicate titles:\n"); print(grep("Replicate", pd14$title, value = TRUE))
