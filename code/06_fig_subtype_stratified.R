#!/usr/bin/env Rscript
# Fig 6: Subtype-stratified, library-size-residualized scores (MF vs Control)
suppressMessages({library(data.table); library(ggplot2)})

d <- fread("03_results/step1_endo_score/03f_subtype_stratified_resid.tsv")

# 只保留三种主要亚型
d <- d[subtype %in% c("Sinusoidal", "Arterial", "Arteriolar")]

# 基因集顺序
d[, gene_set := factor(gene_set, levels = c("YAP_TAZ_target", "Hippo_core",
                                            "Mechanosensor", "Endo_junction"))]
d[, subtype := factor(subtype, levels = c("Sinusoidal", "Arterial", "Arteriolar"))]

# 方法显示名
d[, method := fifelse(method == "ssg", "GSVA",
               fifelse(method == "aucell", "AUCell", "UCell"))]
d[, method := factor(method, levels = c("GSVA", "AUCell", "UCell"))]

# 显著性标记
d[, sig := fifelse(fdr < 0.001, "***",
            fifelse(fdr < 0.01, "**",
             fifelse(fdr < 0.05, "*", "")))]

# 数值精度（delta_median 保留 3 位，cliffs_delta 保留 2 位）
d[, delta_median := round(delta_median, 3)]
d[, cliffs_delta := round(cliffs_delta, 2)]

# 每个 panel 顶部标注 n（MF/Control）
nlab <- d[, .(lab = sprintf("MF %d / Ctrl %d", n_MF[1], n_Ctrl[1])), by = subtype]

# 三种方法的水平错位宽度：0.55 时相邻方法仅隔 0.18 个类别单位，3 字符的星号标签会首尾相接成 "******"；
# 放宽到 0.85（间距 0.28 单位），点与星号共用同一 dodge 宽度以保持对齐
DODGE_W <- 0.85

p <- ggplot(d, aes(x = gene_set, y = cliffs_delta, color = method, shape = method)) +
  geom_hline(yintercept = 0, color = "grey60", linetype = "dashed") +
  geom_point(size = 2.6, position = position_dodge(width = DODGE_W)) +
  # 星号放在所有数据点的最外侧，避免与点重叠
  geom_text(aes(label = sig, group = method,
                y = cliffs_delta + sign(cliffs_delta) * 0.075),
            position = position_dodge(width = DODGE_W), size = 3.2, color = "black", show.legend = FALSE) +
  facet_wrap(~ subtype, nrow = 1) +
  scale_color_manual(values = c("GSVA" = "#4C72B0", "AUCell" = "#DD8452", "UCell" = "#55A868")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  scale_y_continuous(limits = c(-0.42, 0.42)) +
  labs(x = "Gene set", y = "Cliff's delta (MF - Control, residualized)",
       title = "Subtype-stratified mechanotransduction scores after library-size residualization",
       color = "Method", shape = "Method") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 9),
        strip.text = element_text(size = 10, face = "bold"),
        legend.position = "bottom",
        panel.grid.minor = element_blank())

ggsave("04_figs/Fig6_subtype_stratified.png", p, width = 10, height = 4.6, dpi = 600, type = "cairo")
cat("Fig6 saved: 04_figs/Fig6_subtype_stratified.png\n")

# 同时输出精简 CSV 供稿件 Table 5 核对
out <- d[order(subtype, gene_set, method),
         .(subtype, gene_set, method, n_MF, n_Ctrl, delta_median, cliffs_delta, fdr, sig)]
fwrite(out, "03_results/step1_endo_score/03f_subtype_stratified_resid_sig.tsv", sep = "\t")
cat("sig table saved\n")
