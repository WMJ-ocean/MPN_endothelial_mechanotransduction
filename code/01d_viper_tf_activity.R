#!/usr/bin/env Rscript
# 01d_viper_tf_activity.R
# Pure-R implementation of a VIPER-style analytical rank-based enrichment (aREA)
# score (Alvarez et al., Nat Genet 2016) for YAP/TAZ-TEAD transcription-factor
# (TF) activity. Implemented without decoupleR/DoRothEA (which could not be
# installed in this environment: bioconductor.org binaries timed out at ~87 B/s).
#
# For each endothelial cell we rank all genes by expression, then compute the
# Mann-Whitney normalized enrichment score (NES) of the TF target regulon versus
# the background transcriptome. Positive NES = regulon ranked higher than chance
# = higher inferred TF activity. Because it is rank-based within each cell, the
# score is invariant to global expression scaling (unlike value-weighted GSVA),
# providing an orthogonal check on the GSVA/AUCell directional conflict.

suppressMessages({
  library(Seurat); library(SeuratObject); library(Matrix)
})

base <- "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
out  <- file.path(base, "03_results/step1_endo_score")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

## ---- robust read (single/double gzip) --------------------------------
f <- file.path(base, "00_raw/GSE241825_srt_stromal.rds.gz")
raw <- readBin(f, "raw", n = file.info(f)$size)
d1  <- memDecompress(raw, type = "gzip")
d2  <- tryCatch(memDecompress(d1, type = "gzip"), error = function(e) d1)
con <- rawConnection(d2); on.exit(close(con)); obj <- readRDS(con)

feat <- rownames(obj)
md   <- obj[[]]
endo <- rownames(md)[md[["Cell Annotations"]] == "Endothelial-cells"]
ds   <- as.character(md[["Disease Status"]])
grp  <- ifelse(ds == "MF", "MF", "Control")   # Control = Rm_Normal + Rm_MF_PT
names(grp) <- rownames(md)
grp_endo <- grp[endo]

dat <- as.matrix(GetAssayData(obj, layer = "data"))   # log-normalized (matches 01)
cnt <- as.matrix(GetAssayData(obj, layer = "counts"))
lib <- colSums(cnt[, endo, drop = FALSE])

## ---- literature-curated YAP/TAZ-TEAD regulon (filtered to present) ----
# YAP1 / WWTR1 (TAZ) / TEAD1-4 act as a co-activator complex; a shared regulon
# is biologically appropriate. Sub-regulons test program consistency.
regulon_full <- c("CCN1","CCN2","CYR61","CTGF","ANKRD1","AXL","AMOTL2","BIRC5",
                  "MMP2","MMP7","MMP9","SERPINE1","ACTA2","TGFBI","FN1","COL1A1",
                  "COL1A2","ITGB1","ITGB4","AJUBA","MYC","PLK1","CDC20","FOXM1",
                  "TEAD1","TEAD2","TEAD3","TEAD4","YAP1","WWTR1","AMOT","VGLL4")
sub <- list(
  core        = c("CCN1","CCN2","AXL","AMOTL2","BIRC5","MMP2","MMP7","MMP9"),
  adhesion    = c("ACTA2","TGFBI","FN1","COL1A1","COL1A2","ITGB1","ITGB4","AJUBA","AMOT"),
  proliferation = c("MYC","PLK1","CDC20","FOXM1","TEAD1","TEAD2","TEAD3","TEAD4","YAP1","WWTR1")
)
regulons <- c(list(complex = regulon_full), sub)
regulons <- lapply(regulons, function(v) intersect(v, feat))
regulons <- regulons[sapply(regulons, length) >= 3]
cat("Regulon coverage (present/total):\n")
for (nm in names(regulons)) cat(sprintf("  %-14s %2d targets\n", nm, length(regulons[[nm]])))

## ---- VIPER-style aREA (per-cell MWU NES) -----------------------------
viper_aREA <- function(mat, targets, genes) {
  # mat: genes x cells (expression, any monotone transform OK)
  ng  <- length(genes)
  tg  <- intersect(targets, genes)
  nt  <- length(tg); nb <- ng - nt
  if (nt < 3) return(NULL)
  E_U <- nt * nb / 2
  SD_U <- sqrt(nt * nb * (ng + 1) / 12)
  idx <- genes %in% tg
  nc  <- ncol(mat)
  nes <- numeric(nc)
  for (j in seq_len(nc)) {
    r <- rank(mat[, j], ties.method = "average")
    U <- sum(r[idx]) - nt * (nt + 1) / 2
    nes[j] <- (U - E_U) / SD_U
  }
  nes
}

M <- dat[, endo, drop = FALSE]
res <- Filter(Negate(is.null), lapply(regulons, function(tg) viper_aREA(M, tg, feat)))
nes_mat <- do.call(cbind, res)
colnames(nes_mat) <- paste0("viper_", names(res))
rownames(nes_mat) <- endo

## ---- group tests (raw + library-size residualized) -------------------
cliff <- function(a, b) {
  (2 * sum(outer(a, b, `-`) > 0) + sum(outer(a, b, `-`) == 0)) / (length(a) * length(b)) - 1
}
out_tbl <- data.frame()
score_mat <- cbind(nes_mat, libsize = lib[endo])
for (sc in colnames(nes_mat)) {
  x   <- score_mat[, sc]
  a   <- x[grp_endo == "MF"]
  b   <- x[grp_endo == "Control"]
  fit <- lm(x ~ score_mat[, "libsize"])
  resid <- residuals(fit)
  ar  <- resid[grp_endo == "MF"]; br <- resid[grp_endo == "Control"]
  out_tbl <- rbind(out_tbl, data.frame(
    score = sc,
    raw_delta   = median(a) - median(b),
    raw_p       = wilcox.test(a, b, exact = FALSE)$p.value,
    corr_delta  = median(ar) - median(br),
    corr_p      = wilcox.test(ar, br, exact = FALSE)$p.value,
    raw_cliff   = cliff(a, b),
    corr_cliff  = cliff(ar, br),
    cor_lib_rho = cor(x, score_mat[, "libsize"], method = "spearman")
  ))
}
out_tbl$raw_fdr  <- p.adjust(out_tbl$raw_p,  "BH")
out_tbl$corr_fdr <- p.adjust(out_tbl$corr_p, "BH")

cat("\n=== VIPER aREA: MF vs Control endothelial activity ===\n")
print(out_tbl[, c("score","raw_delta","raw_p","raw_fdr","corr_delta","corr_p","corr_fdr","cor_lib_rho")])

write.table(out_tbl, file.path(out, "03_viper_tf_activity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(cell = endo, nes_mat, libsize = lib[endo], grp = grp_endo),
            file.path(out, "03_viper_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWrote 03_viper_tf_activity.tsv and 03_viper_cells.tsv\nDONE\n")
