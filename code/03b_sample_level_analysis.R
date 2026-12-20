#!/usr/bin/env Rscript
# Sample-level (donor/sample pseudobulk) and mixed-effects re-analysis of GSE241825 endothelial scores
# Responds to: cell-level tests treat cells as independent; grouping is at sample level (20 samples: 9 MF, 7 healthy, 4 post-TX)
suppressMessages({library(data.table); library(lme4)})

cells <- fread("03_results/step1_endo_score/02_drift_corrected_cells.tsv")
smap  <- fread("03_results/step1_endo_score/sample_map_endo.tsv")
d <- merge(cells, smap[, .(cell, sample, subtype_raw = subtype)], by = "cell", all.x = TRUE)
stopifnot(nrow(d) == nrow(cells), !anyNA(d$sample))
d[, subtype := fifelse(subtype_raw == "Endothelial_Sinusoidal", "Sinusoidal",
               fifelse(subtype_raw == "Endothelial_arterial", "Arterial",
               fifelse(subtype_raw == "Endothelial_arteriolar", "Arteriolar", "Other")))]
d[, group := fifelse(disease == "MF", "MF", fifelse(disease == "Healthy", "Healthy", "PostTX"))]
d[, grp2 := fifelse(group == "MF", "MF", "Control")]
cat("cells:", nrow(d), " samples:", uniqueN(d$sample), "\n")
print(d[, .(n_cells = .N), by = .(sample, group)][order(group, sample)])

# BH correction counts AUCell/UCell once because their p-values are identical.
bh_dedup_ucell <- function(p, score, id = NULL) {
  keep <- !grepl("^ucell_", score)
  out <- rep(NA_real_, length(p))
  out[keep] <- p.adjust(p[keep], "BH")
  if (is.null(id)) id <- sub("^(ssg|aucell|ucell)_", "", score)
  au <- which(grepl("^aucell_", score)); uc <- which(!keep)
  out[uc] <- out[au[match(id[uc], id[au])]]
  out
}

methods <- c("ssg", "aucell", "ucell")
gsets   <- c("Hippo_core", "YAP_TAZ_target", "Mechanosensor", "Endo_junction")
score_cols  <- as.vector(outer(methods, gsets, paste, sep = "_"))
resid_cols  <- paste0(score_cols, "_resid")

# ---------- 1. sample-level pseudobulk (all endothelial cells) ----------
pb <- rbindlist(lapply(score_cols, function(sc) {
  d[, .(score_col = sc, n_cells = .N,
        mean_score = mean(as.numeric(get(sc))), median_score = median(as.numeric(get(sc))),
        mean_resid = mean(as.numeric(get(paste0(sc, "_resid")))), median_resid = median(as.numeric(get(paste0(sc, "_resid")))),
        median_lib = median(as.numeric(libsize))),
    by = .(sample, group, grp2)]
}))
fwrite(pb, "03_results/step1_endo_score/04_sample_level_pseudobulk.tsv", sep = "\t")

# ---------- 2. sample-level Wilcoxon tests ----------
cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}
contrasts <- list(c("MF", "Control"), c("MF", "Healthy"), c("MF", "PostTX"))
res <- rbindlist(lapply(score_cols, function(sc) {
  rbindlist(lapply(contrasts, function(cc) {
    sub <- if (cc[2] == "Control") pb[score_col == sc] else pb[score_col == sc & group %in% cc]
    g <- ifelse(sub$group == "MF", "MF", "Control")
    a <- sub$mean_score[g == "MF"]; b <- sub$mean_score[g == "Control"]
    ar <- sub$mean_resid[g == "MF"]; br <- sub$mean_resid[g == "Control"]
    data.table(score_col = sc, contrast = paste(cc, collapse = "_vs_"),
               n_MF = length(a), n_Ctrl = length(b),
               raw_delta_mean = mean(a) - mean(b), raw_delta_median = median(a) - median(b),
               raw_cliff = cliff(a, b), raw_p = wilcox.test(a, b, exact = FALSE)$p.value,
               resid_delta_mean = mean(ar) - mean(br), resid_delta_median = median(ar) - median(br),
               resid_cliff = cliff(ar, br), resid_p = wilcox.test(ar, br, exact = FALSE)$p.value)
  }))
}))
res[, raw_fdr := bh_dedup_ucell(raw_p, score_col), by = contrast]
res[contrast == "MF_vs_Control", resid_fdr := bh_dedup_ucell(resid_p, score_col)]
fwrite(res, "03_results/step1_endo_score/04a_sample_level_tests.tsv", sep = "\t")

# ---------- 3. mixed-effects models: score ~ group + (1|sample) ----------
mm <- rbindlist(lapply(score_cols, function(sc) {
  rbindlist(lapply(c("raw", "resid"), function(kind) {
    y <- if (kind == "raw") sc else paste0(sc, "_resid")
    dd <- d[, .(y = get(y), group, sample)]
    dd[, group := factor(group, levels = c("Control", "Healthy", "PostTX", "MF"))]
    dd[, grp2 := factor(ifelse(group == "MF", "MF", "Control"), levels = c("Control", "MF"))]
    fit <- tryCatch(lmer(y ~ grp2 + (1 | sample), data = dd, REML = FALSE), error = function(e) NULL)
    fit0 <- tryCatch(lmer(y ~ 1 + (1 | sample), data = dd, REML = FALSE), error = function(e) NULL)
    if (is.null(fit) || is.null(fit0)) return(NULL)
    an <- anova(fit0, fit)
    co <- summary(fit)$coefficients
    vc <- as.data.frame(VarCorr(fit))
    data.table(score_col = sc, kind = kind,
               beta_MF_vs_Control = co["grp2MF", "Estimate"], SE = co["grp2MF", "Std. Error"],
               t = co["grp2MF", "t value"],
               LRT_chisq = an$Chisq[2], LRT_p = an$`Pr(>Chisq)`[2],
               var_sample = vc$vcov[vc$grp == "sample"], var_resid = vc$vcov[vc$grp == "Residual"],
               ICC = vc$vcov[vc$grp == "sample"] / sum(vc$vcov))
  }))
}))
mm[, fdr := bh_dedup_ucell(LRT_p, score_col), by = kind]
fwrite(mm, "03_results/step1_endo_score/04b_mixed_model_tests.tsv", sep = "\t")

# ---------- 4. subtype-stratified sample-level tests (MF vs Control) ----------
sub <- d[subtype != "Other"]
pbs <- rbindlist(lapply(score_cols, function(sc) {
  sub[, .(score_col = sc, n_cells = .N, mean_score = mean(as.numeric(get(sc))),
          mean_resid = mean(as.numeric(get(paste0(sc, "_resid"))))),
      by = .(subtype, sample, grp2)]
}))
sres <- rbindlist(lapply(score_cols, function(sc) {
  rbindlist(lapply(c("Sinusoidal", "Arterial", "Arteriolar"), function(st) {
    s <- pbs[score_col == sc & subtype == st & n_cells >= 3]
    a <- s$mean_score[s$grp2 == "MF"]; b <- s$mean_score[s$grp2 == "Control"]
    ar <- s$mean_resid[s$grp2 == "MF"]; br <- s$mean_resid[s$grp2 == "Control"]
    if (length(a) < 3 || length(b) < 3) return(NULL)
    data.table(subtype = st, score_col = sc, n_samp_MF = length(a), n_samp_Ctrl = length(b),
               raw_delta = mean(a) - mean(b), raw_cliff = cliff(a, b), raw_p = wilcox.test(a, b, exact = FALSE)$p.value,
               resid_delta = mean(ar) - mean(br), resid_cliff = cliff(ar, br), resid_p = wilcox.test(ar, br, exact = FALSE)$p.value)
  }))
}))
sres[, raw_fdr := bh_dedup_ucell(raw_p, score_col, paste(subtype, sub("^(ssg|aucell|ucell)_", "", score_col)))]
sres[, resid_fdr := bh_dedup_ucell(resid_p, score_col, paste(subtype, sub("^(ssg|aucell|ucell)_", "", score_col)))]
fwrite(sres, "03_results/step1_endo_score/04c_subtype_sample_level_tests.tsv", sep = "\t")

# ---------- 5. within-sample residualization sensitivity ----------
# residualize each score on libsize within each sample (removes only within-sample depth slope),
# then re-test MF vs Control at cell level and at sample level
ws <- copy(d)
for (sc in score_cols) {
  ws[, paste0(sc, "_wsres") := residuals(lm(get(sc) ~ libsize)), by = sample]
}
ws_cell <- rbindlist(lapply(score_cols, function(sc) {
  y <- paste0(sc, "_wsres")
  a <- ws[[y]][ws$grp2 == "MF"]; b <- ws[[y]][ws$grp2 == "Control"]
  data.table(score_col = sc, level = "cell",
             delta = median(a) - median(b), cliff = cliff(a, b),
             p = wilcox.test(a, b, exact = FALSE)$p.value)
}))
ws_cell[, fdr := bh_dedup_ucell(p, score_col)]
ws_pb <- rbindlist(lapply(score_cols, function(sc) {
  ws[, .(m = mean(as.numeric(get(paste0(sc, "_wsres"))))), by = .(sample, grp2)][, score_col := sc]
}))
ws_samp <- rbindlist(lapply(score_cols, function(sc) {
  s <- ws_pb[score_col == sc]
  a <- s$m[s$grp2 == "MF"]; b <- s$m[s$grp2 == "Control"]
  data.table(score_col = sc, level = "sample",
             delta = mean(a) - mean(b), cliff = cliff(a, b),
             p = wilcox.test(a, b, exact = FALSE)$p.value)
}))
ws_samp[, fdr := bh_dedup_ucell(p, score_col)]
fwrite(rbind(ws_cell, ws_samp), "03_results/step1_endo_score/04d_within_sample_residualization.tsv", sep = "\t")

cat("\nDONE\n")
