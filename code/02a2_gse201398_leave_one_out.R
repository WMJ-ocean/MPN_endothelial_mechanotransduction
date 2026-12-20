#!/usr/bin/env Rscript --vanilla
# ============================================================================
# 02a2_gse201398_leave_one_out.R
# Sensitivity analysis for the CML endothelial cohort (GSE201398):
#   does the null result survive exclusion of CML22 (the sample with the
#   highest normalised total, 3.68e6 counts, outside the normal range
#   2.31-2.84e6)?
#   All 5 CML vs 6 normal, and 4 CML (CML22 removed) vs 6 normal.
# Input : E:/BaiduNetdiskDownload/GSE201398_Gene_counts_matrix_analysis.xlsx
#         sheet "CD31+ endothelial cells" (same input as 02a)
# Output: 03_results/validation/gse201398_leave_one_out.tsv
# ============================================================================

base <- "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
out  <- file.path(base, "03_results/validation")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

xlsx <- "E:/BaiduNetdiskDownload/GSE201398_Gene_counts_matrix_analysis.xlsx"
if (!file.exists(xlsx)) stop("Missing ", xlsx)

suppressMessages(library(openxlsx))

df <- read.xlsx(xlsx, sheet = "CD31+ endothelial cells", colNames = TRUE)
gene_sym   <- df[[1]]
samp_cols  <- 8:18
samp_names <- colnames(df)[samp_cols]
keep <- !is.na(gene_sym) & nzchar(trimws(as.character(gene_sym)))
df <- df[keep, ]; gene_sym <- df[[1]]
mat <- as.matrix(df[, samp_cols, drop = FALSE])
colnames(mat) <- make.names(samp_names, unique = TRUE)
mat <- apply(mat, 2, as.numeric)
mat[is.na(mat)] <- 0
rownames(mat) <- make.names(gene_sym, unique = TRUE)

grp <- ifelse(grepl("CML", samp_names, ignore.case = TRUE), "CML", "Normal")

gene_sets <- list(
  Endo_junction  = c("CLDN5","OCLN","TJP1","CDH5","F11R"),
  Mechanosensor  = c("PIEZO1","PIEZO2","TRPV4","KDR","ITGB1","CDH5"),
  Hippo_core     = c("YAP1","WWTR1","TEAD1","TEAD2","TEAD3","TEAD4","LATS1","LATS2","NF2"),
  YAP_TAZ_target = c("CCN1","CCN2","AXL","AMOTL2","BIRC5","MMP2")
)

cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}

drop22 <- !grepl("CML22", samp_names)
rows <- list()

for (nm in names(gene_sets)) {
  gi <- which(toupper(rownames(mat)) %in% toupper(gene_sets[[nm]]))
  sm <- colMeans(mat[gi, , drop = FALSE])
  a <- sm[grp == "CML"];              b <- sm[grp == "Normal"]
  a2 <- sm[grp == "CML" & drop22];    b2 <- b
  rows[[length(rows) + 1]] <- data.frame(
    analysis = "all_5CML_vs_6Normal", gene_set = nm,
    n_CML = length(a), n_Normal = length(b),
    delta_mean = round(mean(a) - mean(b), 2),
    p_wilcoxon = signif(wilcox.test(a, b, exact = FALSE)$p.value, 3),
    cliffs_delta = round(cliff(a, b), 2))
  rows[[length(rows) + 1]] <- data.frame(
    analysis = "excl_CML22_4CML_vs_6Normal", gene_set = nm,
    n_CML = length(a2), n_Normal = length(b2),
    delta_mean = round(mean(a2) - mean(b2), 2),
    p_wilcoxon = signif(wilcox.test(a2, b2, exact = FALSE)$p.value, 3),
    cliffs_delta = round(cliff(a2, b2), 2))
}

res <- do.call(rbind, rows)
print(res)
write.table(res, file.path(out, "gse201398_leave_one_out.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("WROTE", file.path(out, "gse201398_leave_one_out.tsv"), "\n")
