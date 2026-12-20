suppressMessages(library(data.table))
suppressMessages(library(lme4))
sm <- fread("03_results/step1_endo_score/sample_map_endo.tsv")
cd <- fread("03_results/step1_endo_score/02_drift_corrected_cells.tsv", select = c("cell", "libsize"))
m <- merge(sm, cd, by = "cell")
m[, grp := factor(ifelse(disease == "MF", "MF", "Ctrl"), levels = c("Ctrl", "MF"))]
fit_lrt <- function(d) {
  a <- lmer(libsize ~ 1 + (1 | sample), data = d, REML = FALSE)
  b <- lmer(libsize ~ grp + (1 | sample), data = d, REML = FALSE)
  lr <- anova(a, b)
  c(beta = fixef(b)[2], se = sqrt(vcov(b)[2, 2]), p = lr$`Pr(>Chisq)`[2])
}
cat("All:", fit_lrt(m), "\n")
mh <- m[disease %in% c("MF", "Rm_Normal")]
mh[, grp := factor(ifelse(disease == "MF", "MF", "Ctrl"), levels = c("Ctrl", "MF"))]
cat("Healthy-only:", fit_lrt(mh), "\n")
ps <- m[, .(med = median(libsize), n = .N), by = .(sample, disease)]
ps[, grp := ifelse(disease == "MF", "MF", "Ctrl")]
cat("sample medians MF/Ctrl:", median(ps[grp == "MF"]$med), median(ps[grp == "Ctrl"]$med),
    " Wilcoxon p:", wilcox.test(med ~ grp, data = ps, exact = TRUE)$p.value, "\n")
