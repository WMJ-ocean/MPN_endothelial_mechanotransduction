# -*- coding: utf-8 -*-
# 01_endo_mechano_score.R
# 第 1 步：GSE241825 基质亚群 -> 提取内皮细胞 -> 机械转导 3 法评分 -> 跨疾病/亚型比较
# 模块 2（内皮提取/细分）+ 模块 3（AUCell/UCell/ssGSEA 三法评分）
# 说明：AUCell、UCell 缺失包，此处手写实现（纯排名算法），ssGSEA 用 GSVA 包。
suppressMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(GSVA)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

args <- commandArgs(trailingOnly = TRUE)
infile  <- if (length(args) >= 1) args[1] else "00_raw/GSE241825_srt_stromal.rds.gz"
outdir  <- if (length(args) >= 2) args[2] else "03_results/step1_endo_score"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## ---------- 健壮读取（兼容单/双 gzip）----------
read_rds_robust <- function(f) {
  x <- tryCatch(readRDS(gzfile(f)), error = function(e) NULL)
  if (!is.null(x)) return(x)
  raw <- readBin(f, "raw", n = file.info(f)$size)
  d1  <- memDecompress(raw, type = "gzip")
  d2  <- tryCatch(memDecompress(d1, type = "gzip"), error = function(e) d1)
  con <- rawConnection(d2); on.exit(close(con)); readRDS(con)
}
cat("=== reading", infile, "===\n")
obj <- read_rds_robust(infile)
cat("class:", class(obj), " cells:", ncol(obj), " features:", nrow(obj), "\n")

## ---------- 模块 1：4 类力学转导基因集（含别名映射）----------
gs_raw <- list(
  Hippo_core = c("STK3","STK4","SAV1","LATS1","LATS2","MOB1A","MOB1B","NF2","WWC1",
                 "AMOT","YAP1","WWTR1","TEAD1","TEAD2","TEAD3","TEAD4","VGLL4"),
  YAP_TAZ_target = c("CCN1","CYR61","CCN2","CTGF","ANKRD1","AXL","AMOTL2","BIRC5","MMP2"),
  Mechanosensor = c("PIEZO1","PIEZO2","TRPV4","KDR","ITGB1","CDH5"),
  Endo_junction = c("CLDN5","OCLN","TJP1","CDH5","F11R")
)
feat <- rownames(obj)
gs <- list()
cat("\n=== gene-set coverage (intersect with features) ===\n")
for (nm in names(gs_raw)) {
  present <- intersect(gs_raw[[nm]], feat)
  cat(sprintf("  %-16s requested %2d | found %2d | %s\n",
              nm, length(gs_raw[[nm]]), length(present), paste(present, collapse=",")))
  gs[[nm]] <- present
}

## ---------- 模块 2：提取内皮亚群 + 细分 ----------
meta <- obj[[]]
cat("\n=== Disease Status raw table ===\n"); print(table(meta[["Disease Status"]]))
cat("\n=== Cell Annotations table ===\n"); print(table(meta[["Cell Annotations"]]))

endo_idx  <- which(meta[["Cell Annotations"]] == "Endothelial-cells")
endo_cells <- colnames(obj)[endo_idx]
cat("\nendothelial cells extracted:", length(endo_cells), "\n")

# 疾病分组（MF / Healthy / Post-transplant）
ds <- as.character(meta[["Disease Status"]])
# 经 series matrix 逐样本核实（Identifier -> condition）：
#   MF        = 活动期 MF（condition: MF）
#   Rm_Normal = 健康供者（condition: Healthy, "normal control"）
#   Rm_MF_PT  = 移植后缓解期（condition: Healthy，临床正常）
# => 临床对照 = Rm_Normal + Rm_MF_PT；两者均属 "Healthy"
grp_fine <- ifelse(ds == "MF", "MF",
            ifelse(grepl("PT", ds, fixed = TRUE) | grepl("transplant|post", ds, ignore.case = TRUE), "PostTX", "Healthy"))
grp_coarse <- ifelse(ds == "MF", "MF", "Control")   # 疾病 vs 对照(缓解/移植后)
names(grp_fine) <- colnames(obj); names(grp_coarse) <- colnames(obj)
cat("=== Stratified Disease Status (verify) ===\n"); print(table(meta[["Stratified Disease Status"]]))
cat("=== fine grouping ===\n"); print(table(grp_fine))
cat("=== coarse grouping (MF vs Control) ===\n"); print(table(grp_coarse))
endo_grp <- grp_fine[endo_cells]                       # 细分组（用于描述/分图）
endo_grp_coarse <- grp_coarse[endo_cells]              # 粗分组 MF vs Control（用于统计）
cat("endothelial by disease group (fine):\n"); print(table(endo_grp))
cat("endothelial by disease group (coarse, MF vs Control):\n"); print(table(endo_grp_coarse))

# 内皮亚型（用 baryawno_label_subtype 中 Endothelial_* 部分）
sub_raw <- as.character(meta[["baryawno_label_subtype"]][endo_idx])
sub <- ifelse(grepl("Sinusoidal", sub_raw), "Sinusoidal",
       ifelse(grepl("arteriolar", sub_raw), "Arteriolar",
       ifelse(grepl("arterial", sub_raw), "Arterial", "Other")))
names(sub) <- endo_cells

## ---------- 取表达矩阵（data 层，log-normalized）----------
mat_sp <- GetAssayData(obj, layer = "data")[, endo_cells, drop = FALSE]  # genes x cells (sparse)
cat("\nendothelial expression matrix:", nrow(mat_sp), "x", ncol(mat_sp), "\n")

## ---------- 模块 3：三法评分 ----------
# --- ssGSEA (GSVA, 新版 S4 API: 先 gsvaParam) ---
cat("=== ssGSEA (GSVA) ===\n")
gs_list <- gs
mat_dense <- as.matrix(mat_sp)
gp <- gsvaParam(mat_dense, geneSets = gs_list, kcdf = "Gaussian")
ssg <- gsva(gp, verbose = FALSE)
rm(mat_dense)
# 归一化取向：统一为 cells(行) x genesets(列)
if (!is.null(rownames(ssg)) && all(rownames(ssg) %in% colnames(obj))) {
  ssg_mat <- as.data.frame(ssg)                 # 已是 cells x genesets
} else {
  ssg_mat <- as.data.frame(t(ssg))              # 转置成 cells x genesets
}
colnames(ssg_mat) <- paste0("ssg_", colnames(ssg_mat))
ssg_t <- ssg_mat[endo_cells, , drop = FALSE]    # 按内皮细胞取行

# --- AUCell & UCell：手写（每细胞排名）---
# AUCell AUC = (sum(ranks[gs]) - nSet*(nSet+1)/2) / (nSet*(N - nSet))
# UCell      = mean(rank[gs])/N - 0.5   （中心化 Mann-Whitney，~ -0.5..0.5）
cat("=== AUCell / UCell (manual, rank-based) ===\n")
ncells <- ncol(mat_sp); Ngenes <- nrow(mat_sp)
auc_m <- matrix(0, nrow = ncells, ncol = length(gs_list),
                dimnames = list(colnames(mat_sp), names(gs_list)))
ucl_m <- matrix(0, nrow = ncells, ncol = length(gs_list),
                dimnames = list(colnames(mat_sp), names(gs_list)))
# 预计算每基因集在特征矩阵中的行索引
gs_rows <- lapply(gs_list, function(g) which(feat %in% g))
for (i in seq_len(ncells)) {
  x <- as.numeric(mat_sp[, i])
  r <- rank(-x, ties.method = "average")      # 表达越高 rank 越小
  for (k in seq_along(gs_list)) {
    gi <- gs_rows[[k]]; nS <- length(gi)
    rg <- r[gi]
    sumr <- sum(rg)
    auc_m[i, k] <- (sumr - nS * (nS + 1) / 2) / (nS * (Ngenes - nS))
    ucl_m[i, k] <- mean(rg) / Ngenes - 0.5
  }
  if (i %% 500 == 0) cat("  ranked", i, "/", ncells, "\n")
}
auc_t <- as.data.frame(auc_m); colnames(auc_t) <- paste0("aucell_", colnames(auc_m))
ucl_t <- as.data.frame(ucl_m); colnames(ucl_t) <- paste0("ucell_", colnames(ucl_m))
rm(mat_sp)

## ---------- 汇总 per-cell 表 ----------
res <- data.frame(
  cell = endo_cells,
  disease = endo_grp,
  endo_subtype = sub,
  stringsAsFactors = FALSE
)
res <- cbind(res, ssg_t[endo_cells, ], auc_t[endo_cells, ], ucl_t[endo_cells, ])
write.table(res, file = file.path(outdir, "endo_scores.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("written:", file.path(outdir, "endo_scores.tsv"), "\n")

## ---------- 跨疾病比较 + 统计 ----------
# 分组：细分组 res$disease = MF/Healthy/PostTX；粗分组 Control = Healthy+PostTX（均属临床正常）
methods <- list(ssg = "ssg_", aucell = "aucell_", ucell = "ucell_")
res$disease_coarse <- ifelse(res$disease == "MF", "MF", "Control")
comp_rows <- c()
run_test <- function(a, b, lab, m, g) {
  if (length(a) > 1 && length(b) > 1) {
    wt <- wilcox.test(a, b, exact = FALSE)
    cd <- (2*sum(outer(a,b,`-`)>0) + sum(outer(a,b,`-`)==0))/(length(a)*length(b)) - 1
    data.frame(method=m, geneset=g, group=lab, n=NA, median=NA,
               mean=median(a)-median(b), sd=wt$p.value, cliffs_delta=round(cd,4))
  }
}
for (m in names(methods)) {
  for (g in names(gs_list)) {
    col <- paste0(methods[[m]], g)
    vals <- res[[col]]
    # 描述统计：fine 三组
    for (lv in c("MF","Healthy","PostTX")) {
      subv <- vals[res$disease == lv]
      comp_rows <- rbind(comp_rows, data.frame(
        method = m, geneset = g, group = lv,
        n = length(subv), median = median(subv), mean = mean(subv), sd = sd(subv), cliffs_delta = NA))
    }
    a <- vals[res$disease == "MF"]
    ctrl <- vals[res$disease_coarse == "Control"]
    h  <- vals[res$disease == "Healthy"]
    pt <- vals[res$disease == "PostTX"]
    comp_rows <- rbind(comp_rows, run_test(a, ctrl, "MF_vs_Control", m, g))
    comp_rows <- rbind(comp_rows, run_test(a, h,    "MF_vs_Healthy", m, g))
    comp_rows <- rbind(comp_rows, run_test(a, pt,   "MF_vs_PostTX",   m, g))
  }
}
cmp <- comp_rows
desc <- cmp[cmp$group %in% c("MF","Healthy","PostTX"), ]
test <- cmp[cmp$group %in% c("MF_vs_Control","MF_vs_Healthy","MF_vs_PostTX"), ]
colnames(test)[colnames(test) == "mean"] <- "delta_median"
colnames(test)[colnames(test) == "sd"]   <- "p_value"
# AUCell and UCell have identical ranks and p-values here (constant offset).
# Count them once in the BH family, then copy the AUCell FDR to UCell.
test$fdr <- NA_real_
bh_keep <- test$method != "ucell"
test$fdr[bh_keep] <- p.adjust(test$p_value[bh_keep], method = "BH")
au <- which(test$method == "aucell"); uc <- which(test$method == "ucell")
test$fdr[uc] <- test$fdr[au[match(
  paste(test$geneset[uc], test$group[uc]),
  paste(test$geneset[au], test$group[au]))]]
write.table(desc, file = file.path(outdir, "group_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(test, file = file.path(outdir, "MF_vs_Control_test.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\n=== PRIMARY: MF vs Control (合并 Healthy+PostTX) ===\n")
print(test[test$group == "MF_vs_Control", c("method","geneset","delta_median","p_value","fdr")])
cat("\n=== SECONDARY: MF vs Healthy / MF vs PostTX ===\n")
print(test[test$group != "MF_vs_Control", c("method","geneset","group","delta_median","p_value","fdr")])

## ---------- 特异性：内皮 vs 其他基质（平均 log-exp 代理）----------
mat_full <- GetAssayData(obj, layer = "data")
spec_rows <- c()
for (g in names(gs_list)) {
  gi <- which(feat %in% gs_list[[g]])
  if (length(gi) == 0) next
  mean_exp <- as.numeric(Matrix::colMeans(mat_full[gi, , drop = FALSE]))
  df <- data.frame(cell = colnames(obj), mean_exp = mean_exp,
                   anno = as.character(meta[["Cell Annotations"]]))
  agg <- aggregate(mean_exp ~ anno, df, mean)
  for (j in seq_len(nrow(agg))) {
    spec_rows <- rbind(spec_rows, data.frame(geneset = g, celltype = agg$anno[j],
                                             mean_logexp = agg$mean_exp[j]))
  }
}
write.table(spec_rows, file = file.path(outdir, "specificity_meanexp.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\n=== specificity (mean log-exp by cell type), endothelial row flagged ===\n")
print(spec_rows)

## ---------- 图 ----------
red_name <- intersect(Reductions(obj), c("umap","UMAP","umap.endothelial"))
umap_coords <- NULL
if (length(red_name) > 0) {
  umap_coords <- as.data.frame(Embeddings(obj, red_name[1]))[endo_cells, ]
  colnames(umap_coords) <- c("UMAP1","UMAP2")
}
if (is.null(umap_coords)) {
  cat("no umap reduction found; computing PCA+UMAP on endothelial subset...\n")
  eobj <- subset(obj, cells = endo_cells)
  eobj <- ScaleData(eobj, verbose = FALSE)
  eobj <- RunPCA(eobj, verbose = FALSE, npcs = 30)
  eobj <- RunUMAP(eobj, dims = 1:30, verbose = FALSE)
  umap_coords <- as.data.frame(Embeddings(eobj, "umap"))[endo_cells, ]
  colnames(umap_coords) <- c("UMAP1","UMAP2")
}
plot_df <- cbind(umap_coords, res)

# Fig1: UMAP colored by ssGSEA of 4 sets
p1 <- lapply(names(gs_list), function(g) {
  ggplot(plot_df, aes(UMAP1, UMAP2, color = .data[[paste0("ssg_", g)]])) +
    geom_point(size = 0.6) + scale_color_gradientn(colors = rev(brewer.pal(11,"RdBu"))) +
    ggtitle(paste0("ssGSEA: ", g)) + theme_void() + theme(legend.position = "none")
})
fig1 <- wrap_plots(p1, ncol = 2)
ggsave(file.path(outdir, "Fig1_UMAP_ssGSEA.png"), fig1, width = 9, height = 8, dpi = 150)

# Fig2: boxplot of ssGSEA by disease group, 4 sets
p2 <- lapply(names(gs_list), function(g) {
  ggplot(res, aes(x = disease, y = .data[[paste0("ssg_", g)]], fill = disease)) +
    geom_boxplot(outlier.size = 0.5) + ggtitle(g) + theme_minimal() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
})
fig2 <- wrap_plots(p2, ncol = 2)
ggsave(file.path(outdir, "Fig2_boxplot_disease.png"), fig2, width = 9, height = 8, dpi = 150)

# Fig3: scores by endothelial subtype (ssGSEA)
p3 <- lapply(names(gs_list), function(g) {
  ggplot(res, aes(x = endo_subtype, y = .data[[paste0("ssg_", g)]], fill = endo_subtype)) +
    geom_boxplot(outlier.size = 0.5) + ggtitle(g) + theme_minimal() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
})
fig3 <- wrap_plots(p3, ncol = 2)
ggsave(file.path(outdir, "Fig3_boxplot_subtype.png"), fig3, width = 9, height = 8, dpi = 150)

cat("\nDONE. outputs in", outdir, "\n")
