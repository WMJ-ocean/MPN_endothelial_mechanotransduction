#!/usr/bin/env Rscript --vanilla
# ============================================================================
# 02b_gse228995_mouse_endo.R
# Validation cohort 2: GSE228995 (MOUSE, MPL-W515L myelofibrosis model, 10x scRNA-seq)
#   Cross-species replication of the GSE241825 finding:
#     - MF endothelial cells show ~2x global drop in transcript abundance (lib size)
#     - junction/barrier gene set altered
#   Compares MPL (disease) vs GFP (control) endothelial cells.
#
# Input: E:/BaiduNetdiskDownload/GSE228995_RAW.tar
#   FLAT 10x v3 layout:  GSMxxxxxxx_Transcriptomes_NN_{barcodes,features,matrix}.tsv.gz
#   (22 samples, 3 files each). Sample -> group map derived from GEO sample titles
#   (cached via geo-finder; GFP/MPL token embedded in title).
# Sandbox cannot reach NCBI; tar delivered by user on local disk.
# ============================================================================

base <- "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
raw  <- "E:/BaiduNetdiskDownload/GSE228995_RAW.tar"
out  <- file.path(base, "03_results/validation")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

suppressMessages({ library(Seurat); library(SeuratObject); library(Matrix); library(GSVA) })
if (!file.exists(raw)) stop("Missing ", raw)

# ---------------------------------------------------------------------------
# 0. Sample -> group map (MPL = disease model, GFP = control)
#    Source: GEO GSE228995 sample titles (BatchN_SampleM_<GFP|MPL>_<pop>)
# ---------------------------------------------------------------------------
gsm_group <- c(
  "GSM7147187"="GFP","GSM7147188"="MPL","GSM7147189"="GFP","GSM7147190"="MPL",
  "GSM7147191"="MPL","GSM7147192"="MPL","GSM7147193"="GFP","GSM7147194"="GFP",
  "GSM7147195"="MPL","GSM7147196"="GFP","GSM7147197"="MPL","GSM7147198"="MPL",
  "GSM7147199"="GFP","GSM7147200"="GFP","GSM7147201"="MPL","GSM7147202"="GFP",
  "GSM7147203"="MPL","GSM7147204"="MPL","GSM7147205"="GFP","GSM7147206"="GFP",
  "GSM7147207"="GFP","GSM7147208"="MPL")
cat("MPL (disease):", sum(gsm_group=="MPL"), "  GFP (control):", sum(gsm_group=="GFP"), "\n")

# ---------------------------------------------------------------------------
# 1. Inspect flat tar; group entries by GSM prefix
# ---------------------------------------------------------------------------
tf <- untar(raw, list = TRUE)
cat("TAR entries:", length(tf), "\n")
# flat tar: entries like GSMxxxxxxx_Transcriptomes_NN_{barcodes,features,matrix}.tsv.gz
# extract the leading GSM accession robustly (ignores the variable suffix)
gsm_id  <- sub("^(GSM\\d+).*$", "\\1", tf)
entries <- data.frame(entry = tf, gsm = gsm_id, stringsAsFactors = FALSE)
sample_ids <- unique(gsm_id)
cat("Distinct samples in tar:", length(sample_ids), "\n")
# sanity: every sample must have all 3 files
miss <- setdiff(names(gsm_group), sample_ids)
if (length(miss)) warning("Map samples missing from tar: ", paste(miss, collapse=", "))
sample_ids <- intersect(sample_ids, names(gsm_group))
cat("Samples mapped to group:", length(sample_ids), "\n")

cache_rds <- "03_results/validation/gse228995_combined.rds"
if (file.exists(cache_rds)) {
  cat("Loading cached combined object from", cache_rds, "\n")
  combined <- readRDS(cache_rds)
  cat("Cached combined:", ncol(combined), "cells x", nrow(combined), "features\n")
} else {

# ---------------------------------------------------------------------------
# 2. Read each 10x sample; map Ensembl ids -> symbols
# ---------------------------------------------------------------------------
read10x_sym <- function(d) {
  feat <- read.delim(file.path(d, "features.tsv.gz"), header = FALSE,
                     sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  m <- Read10X(d)
  if (all(grepl("^ENSMUSG", rownames(m)))) {
    sym <- feat$V2[match(rownames(m), feat$V1)]
    rownames(m) <- make.names(sym, unique = TRUE)
  }
  m
}

tmp <- tempdir()
mats <- list(); meta_list <- list()
for (gid in sample_ids) {
  d <- file.path(tmp, gid)
  if (dir.exists(d)) unlink(d, recursive = TRUE)
  dir.create(d)
  files_this <- entries$entry[entries$gsm == gid]
  untar(raw, files = files_this, exdir = d)
  # tar is flat -> files land as GSM..._*.tsv.gz; rename to Read10X-expected names
  for (f in files_this) {
    bf <- basename(f)
    newname <- if (grepl("barcodes", bf)) "barcodes.tsv.gz"
               else if (grepl("features", bf)) "features.tsv.gz"
               else "matrix.mtx.gz"
    file.rename(file.path(d, bf), file.path(d, newname))
  }
  m <- tryCatch(read10x_sym(d), error = function(e){ cat("SKIP read fail", gid, ":", e$message, "\n"); NULL })
  if (is.null(m) || ncol(m) == 0) { cat("SKIP empty", gid, "\n"); next }
  colnames(m) <- paste0(gid, "_", colnames(m))
  mats[[gid]]   <- m
  meta_list[[gid]] <- data.frame(disease = rep(gsm_group[gid], ncol(m)),
                                 batch_sample = rep(gid, ncol(m)),
                                 row.names = colnames(m), stringsAsFactors = FALSE)
  cat(sprintf("  read %-12s cells=%d disease=%s\n", gid, ncol(m), gsm_group[gid]))
}
if (length(mats) == 0) stop("No 10x samples read from tar.")
# align to union of genes, then column-bind (robust alternative to Seurat merge)
all_genes <- unique(unlist(lapply(mats, rownames)))
mats_al <- lapply(mats, function(m){
  mm <- Matrix(0, nrow = length(all_genes), ncol = ncol(m), sparse = TRUE)
  rownames(mm) <- all_genes; colnames(mm) <- colnames(m)
  idx <- match(rownames(m), all_genes)
  keep <- !is.na(idx)
  mm[idx[keep], ] <- m[keep, ]
  mm
})
big  <- Reduce(function(a, b) cbind2(a, b), mats_al)
meta <- do.call(rbind, meta_list)
combined <- CreateSeuratObject(big, meta.data = meta, project = "GSE228995")
cat("\nCombined:", ncol(combined), "cells x", nrow(combined), "features\n")

# ---------------------------------------------------------------------------
# 3. Normalize + identify endothelial cells (per-sample top-quartile marker score)
# ---------------------------------------------------------------------------
combined <- NormalizeData(combined, verbose = FALSE)
endo_markers <- c("Pecam1","Cdh5","Kdr","Emcn","Vwf","Tek","Icam2","Cdh11")
present <- intersect(toupper(endo_markers), toupper(rownames(combined)))
cat("Endothelial markers present:", paste(present, collapse=","), "\n")
dat <- GetAssayData(combined, layer = "data")
present <- present[tolower(present) %in% tolower(rownames(combined))]
combined$endo_score <- colSums(dat[match(tolower(present), tolower(rownames(dat))), , drop=FALSE])
combined$is_endo <- FALSE
for (s in unique(combined$batch_sample)) {
  idx <- which(combined$batch_sample == s)
  thr <- quantile(combined$endo_score[idx], 0.75, na.rm = TRUE)
  combined$is_endo[idx] <- combined$endo_score[idx] >= thr
}
cat("Endothelial cells called:", sum(combined$is_endo),
    "(", round(100*mean(combined$is_endo),2), "%)\n")
endo_by_group <- table(combined$disease[combined$is_endo])
print(endo_by_group)
  saveRDS(combined, cache_rds)
  cat("Saved combined object ->", cache_rds, "\n")
}  # end else (build)

# endo_by_group is needed downstream regardless of which branch above ran
endo_by_group <- table(combined$disease[combined$is_endo])

# ---------------------------------------------------------------------------
# 4. Gene-set scoring on endothelial cells (GSVA value-weighted + AUCell rank)
# ---------------------------------------------------------------------------
sub <- subset(combined, subset = is_endo)
dat <- GetAssayData(sub, layer = "data")   # keep sparse (dgCMatrix); do NOT coerce to dense
md  <- sub[[]]
grp <- ifelse(md$disease == "MPL", "MF", "Control")
names(grp) <- rownames(md)

gene_sets <- list(
  Endo_junction  = c("Cldn5","Ocln","Tjp1","Cdh5","F11r"),
  Mechanosensor  = c("Piezo1","Piezo2","Trpv4","Kdr","Itgb1","Cdh5"),
  Hippo_core     = c("Yap1","Wwtr1","Tead1","Tead2","Tead3","Tead4","Lats1","Lats2","Nf2"),
  YAP_TAZ_target = c("Ccn1","Ccn2","Axl","Amotl2","Birc5","Mmp2")
)
gn <- lapply(gene_sets, function(v) rownames(dat)[tolower(rownames(dat)) %in% tolower(v)])
cat("Gene-set coverage (mouse):\n")
for (nm in names(gn)) cat(sprintf("  %-15s %d/%d\n", nm, length(gn[[nm]]), length(gene_sets[[nm]])))

# value-weighted score (GSVA-style mean normalized expression of gene set; sparse-safe)
gn_idx <- lapply(gn, function(v) which(tolower(rownames(dat)) %in% tolower(v)))
ssg <- as.data.frame(sapply(gn_idx, function(idx) colMeans(dat[idx, , drop = FALSE])))
colnames(ssg) <- paste0("ssg_", names(gn))

# rank-weighted AUCell (CSC-slot access: only the k non-zero genes per cell are touched,
# no full-gene scan and no large per-cell allocation -> avoids the 13 GiB dense blow-up)
nG <- nrow(dat); nC <- ncol(dat)
p <- dat@p; i0 <- dat@i; xv <- dat@x
auc <- matrix(0, nrow = nC, ncol = length(gn),
              dimnames = list(NULL, paste0("aucell_", names(gn))))
for (j in seq_len(nC)) {
  a <- p[j] + 1L; b <- p[j + 1L]          # 1-based R indices into the CSC slots
  rows <- i0[a:b] + 1L                      # 0-based -> 1-based row indices
  vals <- xv[a:b]; k <- length(rows)
  if (k == 0) { auc[j, ] <- (nG + 1) / 2; next }
  ord <- order(vals, decreasing = TRUE)
  rnk <- integer(k); rnk[ord] <- seq_len(k)  # 1 = highest expression
  for (gi in seq_along(gn_idx)) {
    pos <- match(gn_idx[[gi]], rows)
    auc[j, gi] <- mean(ifelse(is.na(pos), k + 1, rnk[pos]))
  }
}
auc <- as.data.frame(auc) / nG

libsize <- colSums(GetAssayData(sub, layer = "counts"))   # sparse colSums
sc <- data.frame(cell = rownames(md), ssg, auc,
                 libsize = as.numeric(libsize), grp = grp)

# ---------------------------------------------------------------------------
# 5. MF vs Control on endothelium (raw + library-size residualized)
# ---------------------------------------------------------------------------
cliff <- function(a,b){
  (2*sum(outer(a,b,`-`)>0)+sum(outer(a,b,`-`)==0))/(length(a)*length(b))-1 }
out_tbl <- data.frame()
for (sc_ in c(colnames(ssg), colnames(auc))) {
  a <- sc[[sc_]][sc$grp=="MF"]; b <- sc[[sc_]][sc$grp=="Control"]
  fit <- lm(sc[[sc_]] ~ sc$libsize); res <- residuals(fit)
  ar <- res[sc$grp=="MF"]; br <- res[sc$grp=="Control"]
  out_tbl <- rbind(out_tbl, data.frame(
    score = sc_, raw_delta = signif(median(a)-median(b),4),
    raw_p = signif(wilcox.test(a,b,exact=FALSE)$p.value,4),
    corr_delta = signif(median(ar)-median(br),4),
    corr_p = signif(wilcox.test(ar,br,exact=FALSE)$p.value,4),
    raw_cliff = signif(cliff(a,b),3)))
}
out_tbl$raw_fdr  <- p.adjust(out_tbl$raw_p, "BH")
out_tbl$corr_fdr <- p.adjust(out_tbl$corr_p, "BH")

lib_comp <- data.frame(
  group = c("MF","Control"),
  n_endo = c(sum(sc$grp=="MF"), sum(sc$grp=="Control")),
  median_libsize = c(median(sc$libsize[sc$grp=="MF"]), median(sc$libsize[sc$grp=="Control"])),
  p_libsize = signif(wilcox.test(sc$libsize[sc$grp=="MF"], sc$libsize[sc$grp=="Control"], exact=FALSE)$p.value,4)
)

recovery <- data.frame(
  total_cells = ncol(combined),
  endo_cells = sum(combined$is_endo),
  MF_endo = sum(combined$is_endo & combined$disease == "MPL"),
  Control_endo = sum(combined$is_endo & combined$disease == "GFP")
)
write.table(recovery, file.path(out,"gse228995_endo_recovery.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(out_tbl,  file.path(out, "gse228995_endo_validation.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(lib_comp, file.path(out, "gse228995_endo_libsize.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== GSE228995 endothelial recovery ===\n"); print(recovery, row.names=FALSE)
cat("\n=== GSE228995 library size (MF vs Control) ===\n"); print(lib_comp, row.names=FALSE)
cat("\n=== GSE228995 gene-set validation (raw -> residualized) ===\n"); print(out_tbl, row.names=FALSE)
cat("\nDONE\n")
