#!/usr/bin/env Rscript
# 01e_viper_regulon_filtered.R
# Reviewer-response: re-run the hand-curated YAP/TAZ-TEAD aREA score after
# removing canonical mesenchymal/fibrotic markers (ACTA2, TGFBI, FN1, COL1A1,
# COL1A2) from the endothelial regulon. Rationale: these genes are near-zero in
# endothelium, so their inclusion injects noise rather than signal.
#
# This script reproduces 01d_viper_tf_activity.R with two regulon definitions:
#   (A) full 29-gene regulon (unchanged, for comparison)
#   (B) endothelium-filtered regulon (mesenchymal genes removed)
# and reports raw + library-size-residualized group tests for both, plus the
# per-cell scores needed to update the manuscript.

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

dat <- as.matrix(GetAssayData(obj, layer = "data"))   # log-normalized
cnt <- as.matrix(GetAssayData(obj, layer = "counts"))
lib <- colSums(cnt[, endo, drop = FALSE])

## ---- mesenchymal markers to drop (reviewer point 2.6) ----------------
mesenchymal <- c("ACTA2", "TGFBI", "FN1", "COL1A1", "COL1A2")

## ---- regulon definitions ----------------------------------------------
regulon_full <- c("CCN1","CCN2","CYR61","CTGF","ANKRD1","AXL","AMOTL2","BIRC5",
                  "MMP2","MMP7","MMP9","SERPINE1","ACTA2","TGFBI","FN1","COL1A1",
                  "COL1A2","ITGB1","ITGB4","AJUBA","MYC","PLK1","CDC20","FOXM1",
                  "TEAD1","TEAD2","TEAD3","TEAD4","YAP1","WWTR1","AMOT","VGLL4")

# (B) endothelium-filtered: drop mesenchymal genes
regulon_filtered <- setdiff(regulon_full, mesenchymal)

# sub-regulons, with and without mesenchymal genes
sub_full <- list(
  core          = c("CCN1","CCN2","AXL","AMOTL2","BIRC5","MMP2","MMP7","MMP9"),
  adhesion      = c("ACTA2","TGFBI","FN1","COL1A1","COL1A2","ITGB1","ITGB4","AJUBA","AMOT"),
  proliferation = c("MYC","PLK1","CDC20","FOXM1","TEAD1","TEAD2","TEAD3","TEAD4","YAP1","WWTR1")
)
sub_filtered <- lapply(sub_full, function(v) setdiff(v, mesenchymal))

regulons <- c(
  list(complex_full     = regulon_full,
       complex_filtered = regulon_filtered),
  setNames(lapply(sub_full,     function(v) v), paste0(names(sub_full), "_full")),
  setNames(lapply(sub_filtered, function(v) v), paste0(names(sub_filtered), "_filtered"))
)
regulons <- lapply(regulons, function(v) intersect(v, feat))
regulons <- regulons[sapply(regulons, length) >= 3]

# v15q: core and proliferation contain none of the five mesenchymal genes, so
# their filtered versions are identical to the full versions. Collapse identical
# target sets before scoring and BH correction; count each distinct test once.
reg_key <- vapply(regulons, function(v) paste(sort(unique(v)), collapse = "|"), character(1))
regulons <- regulons[!duplicated(reg_key)]
regulons <- regulons[c("complex_full", "complex_filtered", "core_full",
                       "adhesion_full", "adhesion_filtered", "proliferation_full")]

cat("Regulon coverage (present/total) — full vs endothelium-filtered:\n")
for (nm in names(regulons)) cat(sprintf("  %-22s %2d targets\n", nm, length(regulons[[nm]])))

## ---- VIPER-style aREA (per-cell MWU NES) -----------------------------
viper_aREA <- function(mat, targets, genes) {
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

cat("\n=== VIPER aREA (full vs endothelium-filtered): MF vs Control ===\n")
print(out_tbl[, c("score","raw_delta","raw_fdr","corr_delta","corr_fdr","cor_lib_rho")])

write.table(out_tbl, file.path(out, "03e_viper_regulon_filtered.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# Keep the legacy eight-column per-cell layout (duplicate filtered columns are
# exact copies) while the summary table contains the six distinct tests.
nes_out <- cbind(
  nes_mat[, c("viper_complex_full", "viper_complex_filtered", "viper_core_full",
              "viper_adhesion_full", "viper_proliferation_full")],
  viper_core_filtered = nes_mat[, "viper_core_full"],
  viper_adhesion_filtered = nes_mat[, "viper_adhesion_filtered"],
  viper_proliferation_filtered = nes_mat[, "viper_proliferation_full"]
)
nes_out <- nes_out[, c("viper_complex_full", "viper_complex_filtered", "viper_core_full",
                       "viper_adhesion_full", "viper_proliferation_full",
                       "viper_core_filtered", "viper_adhesion_filtered",
                       "viper_proliferation_filtered")]
write.table(data.frame(cell = endo, nes_out, libsize = lib[endo], grp = grp_endo),
            file.path(out, "03e_viper_cells_filtered.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWrote 03e_viper_regulon_filtered.tsv and 03e_viper_cells_filtered.tsv\nDONE\n")
