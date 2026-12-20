#!/usr/bin/env Rscript
# 01f_subtype_stratified.R
# Reviewer-response: subtype-stratified sensitivity analysis of the four
# mechanotransduction gene-set scores (sinusoidal vs arterial/arteriolar).
# Rationale (reviewer point 2.4): BM sinusoidal and arterial endothelium may
# respond differently to mechanical force; pooling them could dilute or
# confound the aggregate signal. This script re-tests the MF-vs-Control
# contrast within each subtype using the already-computed per-cell scores
# (endo_scores.tsv) and the residualized scores (02_drift_corrected_cells.tsv).

suppressMessages({ library(data.table) })

base <- "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
resd <- file.path(base, "03_results/step1_endo_score")

scores <- fread(file.path(resd, "endo_scores.tsv"))
# drift-corrected (residualized) per-cell scores, if present
corr   <- fread(file.path(resd, "02_drift_corrected_cells.tsv"))

cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}

# ---- group definition (MF vs Control, control = Healthy + PostTX) ----
scores[, grp := ifelse(disease == "MF", "MF", "Control")]

score_cols <- names(scores)[grepl("^ssg_|^aucell_|^ucell_", names(scores))]

# ---- confirm subtype distribution ----
cat("Endothelial subtype distribution (MF vs Control):\n")
print(scores[, .N, by = .(endo_subtype, grp)][order(endo_subtype, grp)])

# ---- raw scores: MF vs Control, stratified by subtype ----
run_strat <- function(dt, cols, resid = FALSE) {
  out <- data.frame()
  subs <- unique(dt$endo_subtype)
  for (st in subs) {
    d <- dt[endo_subtype == st]
    a <- d[grp == "MF"]; b <- d[grp == "Control"]
    if (nrow(a) < 3 || nrow(b) < 3) {
      out <- rbind(out, data.frame(subtype = st, score = NA, method = NA,
        n_MF = nrow(a), n_Ctrl = nrow(b), raw_delta = NA, raw_p = NA,
        raw_cliff = NA, note = "insufficient cells"))
      next
    }
    for (sc in cols) {
      av <- a[[sc]]; bv <- b[[sc]]
      if (all(is.na(av)) || all(is.na(bv))) next
      method <- sub("_.*", "", sc)
      gene_set <- sub("^[a-z]+_", "", sc)
      out <- rbind(out, data.frame(
        subtype = st, score = gene_set, method = method,
        n_MF = length(av), n_Ctrl = length(bv),
        delta_median = median(av, na.rm = TRUE) - median(bv, na.rm = TRUE),
        p_value = wilcox.test(av, bv, exact = FALSE)$p.value,
        cliffs_delta = cliff(av, bv),
        note = ifelse(resid, "residualized", "raw")))
    }
  }
  out
}

raw_strat <- run_strat(scores, score_cols, resid = FALSE)
# Count AUCell/UCell once in BH; their p-values are identical.
raw_strat$fdr <- NA_real_
bh_keep <- raw_strat$method != "ucell"
raw_strat$fdr[bh_keep] <- p.adjust(raw_strat$p_value[bh_keep], "BH")
au <- which(raw_strat$method == "aucell"); uc <- which(raw_strat$method == "ucell")
raw_strat$fdr[uc] <- raw_strat$fdr[au[match(
  paste(raw_strat$subtype[uc], sub("^ucell_", "", raw_strat$score[uc])),
  paste(raw_strat$subtype[au], sub("^aucell_", "", raw_strat$score[au])))]]

cat("\n=== RAW scores: MF vs Control, stratified by subtype ===\n")
print(raw_strat[order(raw_strat$subtype, raw_strat$score, raw_strat$method),
                c("subtype","score","method","n_MF","n_Ctrl","delta_median","p_value","fdr","cliffs_delta")])

# NOTE (v15d, 2026-12-20): the residualized per-subtype table is produced by
# 01g_subtype_stratified_resid.R (fixes the run_strat column-name bug in this
# script and matches Table 5). This script is kept as the RAW-score generator
# only, writing 03f_subtype_stratified_raw.tsv (source of the raw values quoted
# in Section 3.8).

fwrite(raw_strat, file.path(resd, "03f_subtype_stratified_raw.tsv"), sep = "\t")
cat("\nWrote 03f_subtype_stratified_raw.tsv\nDONE\n")
