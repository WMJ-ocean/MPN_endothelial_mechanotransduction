# 01b_drift_corrected_score.R
# 漂移校正（灵敏度分析）：复用 01 脚本已算好的 ssg_/aucell_/ucell_ 分数（与 Fig1-4 同源），
# 仅补算每细胞总计数(libsize)，对每个分数做 "score ~ libsize" 线性回归取残差，
# 再用残差比较 MF vs Control，检验方向悖论是否由全局低表达漂移造成。
suppressMessages({library(Seurat);library(SeuratObject);library(Matrix)})
base <- "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
sc <- read.delim(file.path(base,"03_results/step1_endo_score/endo_scores.tsv"),
                 stringsAsFactors=FALSE)
cat("loaded scores:", nrow(sc), "cells, cols:", paste(colnames(sc),collapse="|"), "\n")

# 重新读取对象以补算 libsize（计数层），不重算分数 -> 与 01 完全同源
f <- file.path(base,"00_raw/GSE241825_srt_stromal.rds.gz")
raw <- readBin(f,"raw",n=file.info(f)$size)
d1  <- memDecompress(raw,type="gzip")
d2  <- tryCatch(memDecompress(d1,type="gzip"),error=function(e) d1)
con <- rawConnection(d2); on.exit(close(con)); obj <- readRDS(con)
cnt  <- as.matrix(GetAssayData(obj,layer="counts"))
lib  <- colSums(cnt[, sc$cell, drop=FALSE])   # named by sc$cell
sc$libsize <- as.numeric(lib[sc$cell])
cat("libsize matched:", sum(!is.na(sc$libsize)), "/", nrow(sc), "\n")

# 粗分组：MF vs Control(=非MF，即 Healthy+PostTX)
sc$grp <- ifelse(sc$disease=="MF","MF","Control")

score_cols <- c(grep("^ssg_",colnames(sc),value=TRUE),
                grep("^aucell_",colnames(sc),value=TRUE),
                grep("^ucell_",colnames(sc),value=TRUE))

out <- data.frame()
for(sc_ in score_cols){
  fit <- lm(sc[[sc_]] ~ sc$libsize); sc[[paste0(sc_,"_resid")]] <- residuals(fit)
  a <- sc[[paste0(sc_,"_resid")]][sc$grp=="MF"]; b <- sc[[paste0(sc_,"_resid")]][sc$grp=="Control"]
  wt <- wilcox.test(a,b,exact=FALSE)
  cd <- (2*sum(outer(a,b,`-`)>0)+sum(outer(a,b,`-`)==0))/(length(a)*length(b))-1
  ra <- sc[[sc_]][sc$grp=="MF"]; rb <- sc[[sc_]][sc$grp=="Control"]
  out <- rbind(out, data.frame(score=sc_,
    raw_delta=median(ra)-median(rb), raw_p=wilcox.test(ra,rb,exact=FALSE)$p.value,
    corr_delta=median(a)-median(b), corr_p=wt$p.value, corr_cliff=cd))
}
# AUCell/UCell are one rank-based family for multiplicity correction.
out$corr_fdr <- NA_real_
bh_keep <- !grepl("^ucell_", out$score)
out$corr_fdr[bh_keep] <- p.adjust(out$corr_p[bh_keep], "BH")
out$corr_fdr[!bh_keep] <- out$corr_fdr[match(
  sub("^ucell_", "aucell_", out$score[!bh_keep]), out$score)]
print(out[,c("score","raw_delta","raw_p","corr_delta","corr_p","corr_cliff","corr_fdr")])

write.table(out, file.path(base,"03_results/step1_endo_score","02_drift_corrected_scores.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
write.table(sc, file.path(base,"03_results/step1_endo_score","02_drift_corrected_cells.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
cat("DONE\n")
