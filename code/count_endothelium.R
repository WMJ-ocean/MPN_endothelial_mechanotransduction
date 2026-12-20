# -*- coding: utf-8 -*-
# count_endothelium.R
# 决策点脚本：载入 GSE241825 的基质子集 (srt_stromal)，统计内皮细胞数量。
# 输出：endothelial_count.tsv（各注释类型的细胞数 + 按标志物定义的内皮细胞数）
suppressMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[1] else "00_raw/GSE241825_srt_stromal.rds.gz"
outdir <- if (length(args) >= 2) args[2] else "03_results"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out_tsv <- file.path(outdir, "endothelial_count.tsv")

cat("=== reading", infile, "===\n")
t0 <- Sys.time()

# 健壮读取：兼容 单 gzip 与 双重 gzip（GEO 个别补充文件会出现 .gz 里再套 .gz）
read_rds_robust <- function(f) {
  # 1) 常规：gzfile 连接（单 gzip）
  x <- tryCatch(readRDS(gzfile(f)), error = function(e) NULL)
  if (!is.null(x)) return(x)
  # 2) 兜底：整文件读为 raw，用 memDecompress 逐层解 gzip
  raw <- readBin(f, "raw", n = file.info(f)$size)
  d1 <- memDecompress(raw, type = "gzip")                 # 外层
  d2 <- tryCatch(memDecompress(d1, type = "gzip"),        # 内层（双重 gzip 时生效）
                 error = function(e) d1)                  # 单层 gzip 时 d1 已是 RDS
  con <- rawConnection(d2)
  on.exit(close(con))
  readRDS(con)
}
obj <- tryCatch(read_rds_robust(infile), error = function(e) {
  stop("cannot read rds.gz: ", e$message)
})
cat("class:", class(obj), "\n")
cat("n cells:", ncol(obj), " n features:", nrow(obj), "\n")
cat("elapsed:", as.numeric(Sys.time() - t0, units = "secs"), "s\n\n")

# ---- 1) 元数据里已有的注释列 ----
meta <- as.data.frame(obj[[]])
cat("=== metadata columns ===\n")
print(colnames(meta))
cat("\n")

# 若已有细胞类型注释列，列出各类细胞数量
anno_cols <- colnames(meta)[grep("cell|type|anno|cluster|label|ident|sub|lineage",
                                  tolower(colnames(meta)))]
if (length(anno_cols) > 0) {
  cat("=== cell-type annotation columns found ===\n")
  for (c in anno_cols) {
    cat("\n-- column:", c, "\n")
    print(table(meta[[c]], useNA = "ifany"))
  }
} else {
  cat("(no obvious annotation column; will rely on marker scoring)\n")
}

# ---- 2) 用内皮标志物给每个细胞打分 ----
# 经典内皮标志：PECAM1(CD31), VWF, CDH5(VE-cadherin), KDR(VEGFR2), EMCN(endomucin)
# 以及排除造血/基质：PTPRC(CD45), COL1A1, ACTA2(平滑肌)
end_markers <- c("PECAM1", "VWF", "CDH5", "KDR", "EMCN")
hem_markers <- c("PTPRC", "CD3D", "CD19", "LYZ", "FCGR3A")
stromal_markers <- c("COL1A1", "ACTA2", "PDGFRB")

# 仅取在数据中存在的标志物
avail_end <- end_markers[end_markers %in% rownames(obj)]
avail_hem <- hem_markers[hem_markers %in% rownames(obj)]
avail_str <- stromal_markers[stromal_markers %in% rownames(obj)]
cat("\n=== available markers ===\n")
cat("endothelial:", paste(avail_end, collapse = ", "), "\n")
cat("hematopoietic:", paste(avail_hem, collapse = ", "), "\n")
cat("stromal:", paste(avail_str, collapse = ", "), "\n\n")

# SeuratObject >=5.0 用 layer= 而非 slot= ；兼容 v4 写法
mat <- tryCatch(GetAssayData(obj, layer = "data"), error = function(e) NULL)
if (is.null(mat)) mat <- GetAssayData(obj, layer = "counts")
if (is.null(mat)) mat <- tryCatch(GetAssayData(obj, slot = "data"), error = function(e) NULL)
if (is.null(mat)) mat <- GetAssayData(obj, slot = "counts")

score_end <- function(markers) {
  m <- mat[markers, , drop = FALSE]
  # 每个细胞在标志物上的平均表达（log 域）→ 必须按列求均值（colMeans），
  # 不能用 rowMeans（那是按基因求均值，长度会变成标记基因数，导致判定全错）
  Matrix::colMeans(m)
}
if (length(avail_end) > 0) {
  end_score <- score_end(avail_end)
} else {
  end_score <- rep(0, ncol(obj))
}
hem_score <- if (length(avail_hem) > 0) score_end(avail_hem) else rep(Inf, ncol(obj))
str_score <- if (length(avail_str) > 0) score_end(avail_str) else rep(0, ncol(obj))

# 内皮定义：内皮标志均值 > 0（即有表达），且高于造血标志，且不低于基质太多
is_endo <- (end_score > 0) & (end_score >= hem_score) & (end_score > str_score * 0.5)

result <- data.frame(
  cell = colnames(obj),
  endo_score = as.numeric(end_score),
  hemo_score = as.numeric(hem_score),
  stromal_score = as.numeric(str_score),
  predicted_endothelium = is_endo,
  stringsAsFactors = FALSE
)
# 合并已有注释（若有）
if (length(anno_cols) > 0) {
  for (c in anno_cols) result[[paste0("anno_", c)]] <- meta[[c]][colnames(obj)]
}

write.table(result, file = out_tsv, sep = "\t", row.names = FALSE, quote = FALSE)

n_endo <- sum(is_endo)
cat("=== DECISION POINT ===\n")
cat("total cells         :", ncol(obj), "\n")
cat("predicted endothelium:", n_endo, "\n")
cat("fraction            :", round(n_endo / ncol(obj) * 100, 1), "%\n")
if (n_endo < 100) {
  cat("VERDICT: <100 endothelial cells -> drop single-cell arm, pivot to MR+bulk\n")
} else if (n_endo < 300) {
  cat("VERDICT: 100-300 -> single-cell is marginal; consider MR+bulk as primary\n")
} else {
  cat("VERDICT: >=300 -> single-cell arm viable\n")
}
cat("\nwritten:", out_tsv, "\n")
