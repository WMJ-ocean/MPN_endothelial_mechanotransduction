#!/usr/bin/env Rscript
# 01h_healthy_only_sensitivity.R
# Z14(b): Healthy-only sensitivity analysis.
# The primary contrast pools healthy donors (n=81) with post-transplant
# remitters (n=228) as control (n=309). Because the ~2-fold library-size gap
# is carried mainly by post-transplant cells (median 9,323.5 vs MF 3,896),
# this script re-runs the MF-vs-control contrast against healthy donors ONLY
# (n=81, 1.21-fold gap), both on raw scores and on library-size-residualized
# scores, and also refits the residualization within MF+Healthy only.
# BH-FDR family = 8 distinct method-family x gene-set tests; AUCell/UCell
# share identical p-values and are counted once (UCell inherits AUCell FDR).
bh_dedup_ucell <- function(x) {
  keep <- !grepl("^ucell_", x$score)
  x$fdr <- NA_real_
  x$fdr[keep] <- p.adjust(x$p_value[keep], "BH")
  x$fdr[!keep] <- x$fdr[match(sub("^ucell_", "aucell_", x$score[!keep]), x$score)]
  x
}

suppressMessages({ library(data.table) })

resd <- "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP/03_results/step1_endo_score"
corr <- fread(file.path(resd, "02_drift_corrected_cells.tsv"))

cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}

score_cols <- grep("^(ssg|aucell|ucell)_.*[^d]$", names(corr), value = TRUE)
score_cols <- score_cols[!grepl("_resid$", score_cols)]
resid_cols <- paste0(score_cols, "_resid")

d <- corr[disease %in% c("MF", "Healthy")]
cat("Healthy-only subset: MF =", sum(d$disease == "MF"), " Healthy =", sum(d$disease == "Healthy"), "\n")

test_pair <- function(a, b) {
  c(delta = median(a, na.rm = TRUE) - median(b, na.rm = TRUE),
    p = wilcox.test(a, b, exact = FALSE)$p.value,
    cliff = cliff(a, b))
}

# --- panel A: raw scores, MF vs Healthy ---
panelA <- do.call(rbind, lapply(score_cols, function(s) {
  a <- d[[s]][d$disease == "MF"]; b <- d[[s]][d$disease == "Healthy"]
  t <- test_pair(a, b)
  data.frame(panel = "raw_MF_vs_Healthy", score = s,
             n_MF = length(a), n_Healthy = length(b),
             delta_median = t[["delta"]], p_value = t[["p"]], cliffs_delta = t[["cliff"]])
}))
panelA <- bh_dedup_ucell(panelA)

# --- panel B: residualized scores (primary fit, all cells), MF vs Healthy ---
panelB <- do.call(rbind, lapply(resid_cols, function(s) {
  a <- d[[s]][d$disease == "MF"]; b <- d[[s]][d$disease == "Healthy"]
  t <- test_pair(a, b)
  data.frame(panel = "resid_primaryfit_MF_vs_Healthy", score = sub("_resid$", "", s),
             n_MF = length(a), n_Healthy = length(b),
             delta_median = t[["delta"]], p_value = t[["p"]], cliffs_delta = t[["cliff"]])
}))
panelB <- bh_dedup_ucell(panelB)

# --- panel C: residualization refit within MF+Healthy only ---
panelC <- do.call(rbind, lapply(score_cols, function(s) {
  dd <- d[!is.na(d[[s]]) & !is.na(d$libsize)]
  fit <- lm(dd[[s]] ~ dd$libsize)
  dd$r <- residuals(fit)
  a <- dd$r[dd$disease == "MF"]; b <- dd$r[dd$disease == "Healthy"]
  t <- test_pair(a, b)
  data.frame(panel = "resid_refit_MF_Healthy_only", score = s,
             n_MF = length(a), n_Healthy = length(b),
             delta_median = t[["delta"]], p_value = t[["p"]], cliffs_delta = t[["cliff"]])
}))
panelC <- bh_dedup_ucell(panelC)

out <- rbind(panelA, panelB, panelC)
out <- out[, c("panel", "score", "n_MF", "n_Healthy", "delta_median", "p_value", "fdr", "cliffs_delta")]
fwrite(out, file.path(resd, "03g_healthy_only_sensitivity.tsv"), sep = "\t")
print(out, row.names = FALSE, digits = 4)
cat("\nWrote 03g_healthy_only_sensitivity.tsv\nDONE\n")
