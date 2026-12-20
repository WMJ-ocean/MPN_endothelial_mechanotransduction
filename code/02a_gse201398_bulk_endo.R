#!/usr/bin/env Rscript --vanilla
# ============================================================================
# 02a_gse201398_bulk_endo.R
# Validation cohort 1: GSE201398 (HUMAN bone-marrow endothelial cells, bulk RNA-seq)
#   Disease: CML (chronic myeloid leukemia)  -> tests whether the "endothelial
#   junction / barrier" signal seen in MF (GSE241825) is specific to MF or a
#   general bone-marrow-endothelial feature.
# Compares CML_EC (n=5) vs normal BM EC (nBM_EC, n=6).
#
# Input: E:/BaiduNetdiskDownload/GSE201398_Gene_counts_matrix_analysis.xlsx
#   sheet "CD31+ endothelial cells" = a DESeq2-style table:
#     col1 SYMBOL, cols 2-7 DE stats, cols 8-18 = 11 endothelial samples
#     (values are DESeq2 normalized counts).
# Sandbox cannot reach NCBI; file delivered by the user on local disk.
# ============================================================================

base <- "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
out  <- file.path(base, "03_results/validation")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

xlsx <- "E:/BaiduNetdiskDownload/GSE201398_Gene_counts_matrix_analysis.xlsx"
if (!file.exists(xlsx)) stop("Missing ", xlsx)

suppressMessages(library(openxlsx))

cat("Reading xlsx sheet 'CD31+ endothelial cells' ...\n")
df <- read.xlsx(xlsx, sheet = "CD31+ endothelial cells", colNames = TRUE)
cat("dims:", nrow(df), "genes x", ncol(df), "cols\n")

# col1 = SYMBOL, cols 2-7 = DE stats, cols 8-18 = 11 endothelial samples
gene_sym   <- df[[1]]
samp_cols  <- 8:18
samp_names <- colnames(df)[samp_cols]
# openxlsx pads to the Excel max row; drop empty trailing rows first
keep <- !is.na(gene_sym) & nzchar(trimws(as.character(gene_sym)))
df <- df[keep, ]; gene_sym <- df[[1]]
mat <- as.matrix(df[, samp_cols, drop = FALSE])
colnames(mat) <- make.names(samp_names, unique = TRUE)
mat <- apply(mat, 2, as.numeric)
mat[is.na(mat)] <- 0
# apply() strips rownames -> re-assign AFTER coercion
rownames(mat) <- make.names(gene_sym, unique = TRUE)
cat("Expr matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")

# Group: CML vs Normal (by sample-name token)
grp <- ifelse(grepl("CML", samp_names, ignore.case = TRUE), "CML", "Normal")
cat("\nEndothelial samples:\n")
print(data.frame(sample = samp_names, group = grp))
if (sum(grp == "Normal") < 3 || sum(grp == "CML") < 3)
  stop("Too few endothelial samples to compare (need >=3 per group).")

# ---------------------------------------------------------------------------
# Global abundance (values are DESeq2 normalized counts, non-integer)
# ---------------------------------------------------------------------------
libsize  <- colSums(mat)
detected <- colSums(mat > 0)
mean_exp <- colMeans(mat)
sample_tab <- data.frame(sample   = samp_names, group = grp,
                         sum_norm = signif(libsize, 4),
                         detected = detected,
                         mean_exp = signif(mean_exp, 4))
cat("\nSample-level abundance:\n"); print(sample_tab)
write.table(sample_tab, file.path(out, "gse201398_sample_table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# Gene-set + key-gene comparison: Normal vs CML endothelial (Wilcoxon + Cliff)
# ---------------------------------------------------------------------------
gene_sets <- list(
  Endo_junction  = c("CLDN5","OCLN","TJP1","CDH5","F11R"),
  Mechanosensor  = c("PIEZO1","PIEZO2","TRPV4","KDR","ITGB1","CDH5"),
  Hippo_core     = c("YAP1","WWTR1","TEAD1","TEAD2","TEAD3","TEAD4","LATS1","LATS2","NF2"),
  YAP_TAZ_target = c("CCN1","CCN2","AXL","AMOTL2","BIRC5","MMP2")
)

cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}

res_rows <- list()
key_genes <- unique(unlist(gene_sets))
for (g in key_genes) {
  gi <- which(toupper(rownames(mat)) == toupper(g))
  if (length(gi) == 0) next
  vals <- mat[gi[1], ]
  a <- vals[grp == "CML"]; b <- vals[grp == "Normal"]
  wt <- wilcox.test(a, b, exact = FALSE)
  res_rows[[paste0("gene:", g)]] <- data.frame(
    feature = g, type = "gene",
    CML_mean = signif(mean(a), 4), Normal_mean = signif(mean(b), 4),
    delta = signif(mean(a) - mean(b), 4),
    p = signif(wt$p.value, 4), cliff = signif(cliff(a, b), 3))
}
for (nm in names(gene_sets)) {
  gi <- which(toupper(rownames(mat)) %in% toupper(gene_sets[[nm]]))
  if (length(gi) == 0) { cat("WARN no hits for", nm, "\n"); next }
  cat(sprintf("  set %-15s hits %d/%d\n", nm, length(gi), length(gene_sets[[nm]])))
  set_mean <- colMeans(mat[gi, , drop = FALSE])
  a <- set_mean[grp == "CML"]; b <- set_mean[grp == "Normal"]
  wt <- wilcox.test(a, b, exact = FALSE)
  res_rows[[paste0("set:", nm)]] <- data.frame(
    feature = nm, type = "geneset",
    CML_mean = signif(mean(a), 4), Normal_mean = signif(mean(b), 4),
    delta = signif(mean(a) - mean(b), 4),
    p = signif(wt$p.value, 4), cliff = signif(cliff(a, b), 3))
}
res <- do.call(rbind, res_rows)
res$fdr <- p.adjust(res$p, "BH")
write.table(res, file.path(out, "gse201398_endo_validation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== GSE201398 endothelial validation (CML vs Normal) ===\n")
print(res, row.names = FALSE)

cat("\nDONE ->", file.path(out, "gse201398_endo_validation.tsv"), "\n")
