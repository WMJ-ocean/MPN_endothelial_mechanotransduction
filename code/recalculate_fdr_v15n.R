#!/usr/bin/env Rscript
# T39 / v15n: recount AUCell/UCell as one rank-based family in every BH family.
# Raw p-values and effect sizes are unchanged. UCell rows are retained for
# completeness and inherit the corresponding AUCell adjusted P value.
suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[1] else "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
resd <- file.path(base, "03_results", "step1_endo_score")

bh_values <- function(p, score, id = NULL) {
  keep <- !grepl("^ucell($|_)", score)
  out <- rep(NA_real_, length(p))
  out[keep] <- p.adjust(p[keep], method = "BH")
  if (is.null(id)) id <- sub("^(ssg|aucell|ucell)($|_)", "", score)
  au <- which(grepl("^aucell($|_)", score))
  uc <- which(!keep)
  out[uc] <- out[au[match(id[uc], id[au])]]
  if (anyNA(out)) stop("BH mapping failed")
  out
}

read_tsv <- function(n) fread(file.path(resd, n), na.strings = c("NA", ""))
write_tsv <- function(x, n) fwrite(x, file.path(resd, n), sep = "\t", quote = FALSE, na = "")

# Cell-level raw scores: 36 algorithm-level tests -> 24 distinct tests.
x <- read_tsv("MF_vs_Control_test.tsv")
x[, fdr := bh_values(p_value, method, paste(geneset, group))]
write_tsv(x, "MF_vs_Control_test.tsv")

# Legacy remission-only table: 12 -> 8 (same family as 03g raw panel).
if (file.exists(file.path(resd, "MF_vs_Healthy_test.tsv"))) {
  x <- read_tsv("MF_vs_Healthy_test.tsv")
  x[, fdr := bh_values(p_value, method, paste(geneset, group))]
  write_tsv(x, "MF_vs_Healthy_test.tsv")
}

# Cell-level residualized scores: 12 -> 8.
x <- read_tsv("02_drift_corrected_scores.tsv")
x[, corr_fdr := bh_values(corr_p, score)]
write_tsv(x, "02_drift_corrected_scores.tsv")

# Subtype-stratified cell-level raw and residualized scores: 48 -> 32 each.
x <- read_tsv("03f_subtype_stratified_raw.tsv")
x[, fdr := bh_values(p_value, method, paste(subtype, sub("^(ssg|aucell|ucell)_", "", score)))]
write_tsv(x, "03f_subtype_stratified_raw.tsv")
x <- read_tsv("03f_subtype_stratified_resid.tsv")
x[, fdr := bh_values(p_value, method, paste(subtype, gene_set))]
write_tsv(x, "03f_subtype_stratified_resid.tsv")

# Remission-only sensitivity panels: 12 -> 8 per panel.
x <- read_tsv("03g_healthy_only_sensitivity.tsv")
x[, fdr := bh_values(p_value, score), by = panel]
write_tsv(x, "03g_healthy_only_sensitivity.tsv")

# Sample-averaged tests: 12 -> 8 per contrast; residualized primary family 12 -> 8.
x <- read_tsv("04a_sample_level_tests.tsv")
x[, raw_fdr := bh_values(raw_p, score_col), by = contrast]
x[contrast == "MF_vs_Control", resid_fdr := bh_values(resid_p, score_col)]
write_tsv(x, "04a_sample_level_tests.tsv")

# Per-cell mixed models with a random intercept for sample: 12 -> 8 per kind.
x <- read_tsv("04b_mixed_model_tests.tsv")
x[, fdr := bh_values(LRT_p, score_col), by = kind]
write_tsv(x, "04b_mixed_model_tests.tsv")

# Subtype sample-level tests: 36 -> 24.
x <- read_tsv("04c_subtype_sample_level_tests.tsv")
x[, raw_fdr := bh_values(raw_p, score_col, paste(subtype, sub("^(ssg|aucell|ucell)_", "", score_col)))]
x[, resid_fdr := bh_values(resid_p, score_col, paste(subtype, sub("^(ssg|aucell|ucell)_", "", score_col)))]
write_tsv(x, "04c_subtype_sample_level_tests.tsv")

# Within-sample residualization: 12 -> 8 per analysis level.
x <- read_tsv("04d_within_sample_residualization.tsv")
x[, fdr := bh_values(p, score_col), by = level]
write_tsv(x, "04d_within_sample_residualization.tsv")

cat("v15n BH recalculation complete: AUCell/UCell counted once; all rows retained.\n")
