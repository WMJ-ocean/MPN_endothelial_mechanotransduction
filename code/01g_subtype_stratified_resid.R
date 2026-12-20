#!/usr/bin/env Rscript
# 01g_subtype_stratified_resid.R
# Residualized (library-size-corrected) scores, MF vs Control, stratified by
# endothelial subtype. Fixes the run_strat column-name bug in 01f and reports
# the corrected per-subtype tests that the reviewer (point 2.4) requested.

suppressMessages({ library(data.table) })

base <- "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
resd <- file.path(base, "03_results/step1_endo_score")

corr <- fread(file.path(resd, "02_drift_corrected_cells.tsv"))
corr[, grp := ifelse(disease == "MF", "MF", "Control")]

cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}

resid_cols <- names(corr)[grepl("_resid$", names(corr))]

out <- data.frame()
for (st in unique(corr$endo_subtype)) {
  d <- corr[endo_subtype == st]
  a <- d[grp == "MF"]; b <- d[grp == "Control"]
  if (nrow(a) < 3 || nrow(b) < 3) next
  for (sc in resid_cols) {
    av <- a[[sc]]; bv <- b[[sc]]
    if (all(is.na(av)) || all(is.na(bv))) next
    method  <- sub("_.*", "", sc)
    geneset <- sub("_resid$", "", sub("^[a-z]+_", "", sc))
    out <- rbind(out, data.frame(
      subtype = st, method = method, gene_set = geneset,
      n_MF = length(av), n_Ctrl = length(bv),
      delta_median = median(av, na.rm = TRUE) - median(bv, na.rm = TRUE),
      p_value = wilcox.test(av, bv, exact = FALSE)$p.value,
      cliffs_delta = cliff(av, bv), stringsAsFactors = FALSE))
  }
}
# Count AUCell/UCell once in BH; their p-values are identical.
out$fdr <- NA_real_
bh_keep <- out$method != "ucell"
out$fdr[bh_keep] <- p.adjust(out$p_value[bh_keep], "BH")
au <- which(out$method == "aucell"); uc <- which(out$method == "ucell")
out$fdr[uc] <- out$fdr[au[match(
  paste(out$subtype[uc], out$gene_set[uc]),
  paste(out$subtype[au], out$gene_set[au]))]]

cat("=== RESIDUALIZED scores: MF vs Control, stratified by subtype ===\n")
print(out[order(out$subtype, out$gene_set, out$method),
          c("subtype","gene_set","method","n_MF","n_Ctrl","delta_median","p_value","fdr","cliffs_delta")],
      row.names = FALSE)

fwrite(out, file.path(resd, "03f_subtype_stratified_resid.tsv"), sep = "\t")
cat("\nWrote 03f_subtype_stratified_resid.tsv\nDONE\n")
