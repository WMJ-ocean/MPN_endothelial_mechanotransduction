#!/usr/bin/env Rscript
# 01i_annotation_concordance.R
# Concordance of the deposited endothelial annotation (Cell Annotations ==
# "Endothelial-cells", n=2,110) with (a) the three additional label columns
# supplied by the original authors and (b) an independent five-gene marker
# score (mean log-expression of PECAM1, VWF, CDH5, KDR, EMCN) computed in
# count_endothelium.R.
# Source for the numbers quoted in Sections 2.2 and 3.1 (v15f).
# Output: 03_results/step1_endo_score/03h_annotation_concordance.tsv

suppressMessages({
  library(SeuratObject)
  library(data.table)
})

base <- "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
rds  <- file.path(base, "00_raw/GSE241825_srt_stromal.rds.gz")
cnt  <- file.path(base, "03_results/replication/endothelial_count.tsv")
outf <- file.path(base, "03_results/step1_endo_score/03h_annotation_concordance.tsv")

read_rds_robust <- function(f) {
  x <- tryCatch(readRDS(gzfile(f)), error = function(e) NULL)
  if (!is.null(x)) return(x)
  raw <- readBin(f, "raw", n = file.info(f)$size)
  d1 <- memDecompress(raw, type = "gzip")
  d2 <- tryCatch(memDecompress(d1, type = "gzip"), error = function(e) d1)
  con <- rawConnection(d2); on.exit(close(con)); readRDS(con)
}

obj  <- read_rds_robust(rds)
meta <- obj[[]]
endo <- meta[["Cell Annotations"]] == "Endothelial-cells"
n_endo <- sum(endo, na.rm = TRUE)
cat("cells:", nrow(meta), " endothelial:", n_endo, "\n")

# ---- (a) author label columns ----
cols <- list(
  hcpa_label              = function(x) grepl("endothel", tolower(x)),
  baccin_labels           = function(x) grepl("(^| )ECs$", x),
  baryawno_label_CellType = function(x) grepl("endothel", tolower(x)),
  baryawno_label_subtype  = function(x) grepl("^Endothelial_", x)
)

rows <- list()
for (cl in names(cols)) {
  v   <- as.character(meta[[cl]])
  hit <- cols[[cl]](v) & !is.na(v)
  within  <- sum(hit & endo, na.rm = TRUE)
  tot_hit <- sum(hit, na.rm = TRUE)
  rows[[length(rows) + 1]] <- data.frame(
    item = cl, metric = "concordant_within_endo",
    numerator = within, denominator = n_endo,
    pct = round(100 * within / n_endo, 1))
  rows[[length(rows) + 1]] <- data.frame(
    item = cl, metric = "ec_calls_within_endo",
    numerator = within, denominator = tot_hit,
    pct = round(100 * within / tot_hit, 1))
  cat(sprintf("  %-24s within-endo %4d/%d (%.1f%%) | reverse %4d/%d (%.1f%%)\n",
              cl, within, n_endo, 100 * within / n_endo, within, tot_hit,
              100 * within / tot_hit))
}

# subtype breakdown of the 2,110 endothelial cells
sub <- as.character(meta[["baryawno_label_subtype"]][endo])
tab <- table(sub)
for (k in names(tab)) {
  rows[[length(rows) + 1]] <- data.frame(
    item = paste0("subtype:", k), metric = "n_cells",
    numerator = as.integer(tab[[k]]), denominator = n_endo,
    pct = round(100 * tab[[k]] / n_endo, 1))
}

# ---- (b) independent marker score ----
cnt <- fread(cnt)
cnt <- cnt[match(rownames(meta), cell)]
stopifnot(identical(cnt$cell, rownames(meta)))
ms  <- cnt$endo_score
pos <- ms[endo]; neg <- ms[!endo]
auc <- as.numeric(wilcox.test(pos, neg, exact = FALSE)$statistic) /
       (length(pos) * length(neg))
cat(sprintf("marker score: median endo %.3f vs non-endo %.3f; AUC %.4f; >0 in %.1f%% of endo\n",
            median(pos, na.rm = TRUE), median(neg, na.rm = TRUE), auc,
            100 * mean(pos > 0, na.rm = TRUE)))
rows[[length(rows) + 1]] <- data.frame(item = "marker_score", metric = "median_endo",
  numerator = NA, denominator = n_endo, pct = round(median(pos, na.rm = TRUE), 3))
rows[[length(rows) + 1]] <- data.frame(item = "marker_score", metric = "median_non_endo",
  numerator = NA, denominator = length(neg), pct = round(median(neg, na.rm = TRUE), 3))
rows[[length(rows) + 1]] <- data.frame(item = "marker_score", metric = "auc_endo_vs_non",
  numerator = NA, denominator = length(neg), pct = round(auc, 3))
rows[[length(rows) + 1]] <- data.frame(item = "marker_score", metric = "pct_endo_above_zero",
  numerator = sum(pos > 0, na.rm = TRUE), denominator = n_endo,
  pct = round(100 * mean(pos > 0, na.rm = TRUE), 1))

out <- do.call(rbind, rows)
out <- out[, c("item", "metric", "numerator", "denominator", "pct")]
fwrite(out, outf, sep = "\t")
cat("\nWrote", basename(outf), "rows:", nrow(out), "\nDONE\n")
