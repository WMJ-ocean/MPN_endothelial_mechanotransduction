# extract_umap.R
# 从 GSE241825_srt_stromal.rds.gz 抽取 UMAP 坐标、总计数、注释，供 Python 出图
base <- "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
infile <- file.path(base, "00_raw/GSE241825_srt_stromal.rds.gz")
outdir <- file.path(base, "03_results/step1_endo_score")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

suppressMessages({ library(Seurat); library(SeuratObject); library(Matrix) })

read_rds_robust <- function(f) {
  x <- tryCatch(readRDS(gzfile(f)), error = function(e) NULL)
  if (!is.null(x)) return(x)
  raw <- readBin(f, "raw", n = file.info(f)$size)
  d1  <- memDecompress(raw, type = "gzip")
  d2  <- tryCatch(memDecompress(d1, type = "gzip"), error = function(e) d1)
  con <- rawConnection(d2); on.exit(close(con)); readRDS(con)
}
obj <- read_rds_robust(infile)
cat("cells:", ncol(obj), "features:", nrow(obj), "\n")
cat("Reductions:", paste(Reductions(obj), collapse=", "), "\n")

# UMAP reduction (优先 umap)
red <- intersect(Reductions(obj), c("umap","UMAP"))[1]
if (length(red) == 0) stop("no umap reduction in object")
emb <- as.data.frame(Embeddings(obj, red))
colnames(emb) <- c("UMAP1","UMAP2")
emb$cell <- rownames(emb)

meta <- obj[[]]
# 总计数
if ("nCount_RNA" %in% colnames(meta)) {
  tc <- meta$nCount_RNA
} else {
  tc <- Matrix::colSums(GetAssayData(obj, layer = "counts"))
}
meta$total_counts <- as.numeric(tc)
meta$cell <- rownames(meta)

# 疾病分组（与 01 脚本一致）
ds <- as.character(meta[["Disease Status"]])
grp <- ifelse(ds == "MF", "MF",
       ifelse(grepl("PT", ds, fixed = TRUE) | grepl("transplant|post", ds, ignore.case = TRUE), "PostTX", "Healthy"))
meta$disease <- grp
meta$cell_annotation <- as.character(meta[["Cell Annotations"]])
meta$is_endo <- meta$cell_annotation == "Endothelial-cells"

df <- merge(emb, meta[, c("cell","total_counts","disease","cell_annotation","is_endo")], by = "cell")

# 全细胞
write.table(df[, c("cell","UMAP1","UMAP2","total_counts","disease","cell_annotation","is_endo")],
            file.path(outdir, "umap_all_cells.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

# 仅内皮
endo <- df[df$is_endo, c("cell","UMAP1","UMAP2","disease","cell_annotation")]
write.table(endo, file.path(outdir, "umap_endo_cells.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

cat("wrote umap_all_cells.tsv (", nrow(df), "cells) and umap_endo_cells.tsv (", nrow(endo), "endo)\n")
cat("DONE\n")
