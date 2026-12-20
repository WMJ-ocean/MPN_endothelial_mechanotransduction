#!/usr/bin/env Rscript
# 01c_viper_tf_activity.R  (canonical decoupleR + DoRothEA, corrected for dorothea 1.22.0)
# Independent validation of endothelial YAP/TAZ-TEAD transcriptional activity using
# the canonical decoupleR VIPER method on the DoRothEA regulon network.
#
# NOTE (dorothea 1.22.0): get_dorothea() no longer exists; use the dorothea_hs object.
# YAP1/WWTR1 (TAZ) are transcriptional co-activators and are NOT directly annotated in
# DoRothEA; their activity is read out through the TEAD1-4 family. We therefore test
# TEAD1-4 (plus YAP1/WWTR1 for completeness, expected empty).
args <- commandArgs(trailingOnly = TRUE)
base   <- "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
infile <- ifelse(length(args)>=1, args[1], file.path(base,"00_raw/GSE241825_srt_stromal.rds.gz"))
outdir <- ifelse(length(args)>=2, args[2], file.path(base,"03_results/step1_endo_score"))

suppressMessages({library(Seurat); library(SeuratObject); library(Matrix)
                  library(decoupleR); library(dorothea)})
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

# --- robust read (single/double gzip) ---
read_dgz <- function(f){
  raw <- readBin(f, "raw", n=file.info(f)$size)
  d1 <- memDecompress(raw, type="gzip")
  d2 <- tryCatch(memDecompress(d1, type="gzip"), error=function(e) d1)
  con <- rawConnection(d2); on.exit(close(con)); readRDS(con)
}
obj <- read_dgz(infile)
md  <- obj[[]]
endo <- rownames(md)[md[["Cell Annotations"]]=="Endothelial-cells"]
ds  <- as.character(md[["Disease Status"]])
grp <- ifelse(ds=="MF","MF",
       ifelse(grepl("PT",ds,fixed=TRUE)|grepl("transplant|post",ds,ignore.case=TRUE),"PostTX","Healthy"))
names(grp) <- rownames(md)
cat(sprintf("endothelial cells: %d (MF %d / Healthy %d / PostTX %d)\n", length(endo),
            sum(grp[endo]=="MF"), sum(grp[endo]=="Healthy"), sum(grp[endo]=="PostTX")))

# expression matrix (genes x cells) on log-normalized data layer
mat <- as.matrix(GetAssayData(obj, layer="data"))[, endo, drop=FALSE]

# --- DoRothEA network (human) via dorothea_hs ---
net <- dorothea_hs
# decoupleR expects columns: source (=TF), target (=gene), mor (mode of regulation)
# dorothea_hs columns are: tf, confidence, target, mor  -> rename tf->source
colnames(net)[colnames(net)=="tf"] <- "source"
net <- net[, c("source","target","mor")]

tfs <- c("YAP1","WWTR1","TEAD1","TEAD2","TEAD3","TEAD4")
net_tf <- net[net$source %in% tfs, ]
cat(sprintf("DoRothEA interactions retained for target TFs: %d\n", nrow(net_tf)))
print(table(net_tf$source))

# --- decouple viper ---
# decoupleR 2.16.0: use `statistics` (not `methods`); .mor passed via args list.
res <- tryCatch(
  decouple(mat = mat, network = net_tf, .source = "source", .target = "target",
           statistics = "viper",
           args = list(viper = list(.mor = "mor", verbose = FALSE))),
  error = function(e){ cat("decouple error:", conditionMessage(e), "\n"); NULL }
)
if (is.null(res)) { cat("ABORT: decouple failed\n"); quit(status=1) }

# decouple() returns long tibble: columns include `statistic` (method name),
# `source` (TF), `condition` (cell), and the actual score column (also `statistic`? no)
# -> print colnames to be safe, then extract score by the viper score column.
cat("\ndecouple result columns:", paste(colnames(res), collapse=", "), "\n")
# decoupleR result columns: statistic(方法名), source, condition, score, p_value
# The activity score column is named `score`.
act  <- res[res$statistic=="viper", ]
wide <- reshape2::dcast(act, source ~ condition, value.var="score")
rownames(wide) <- wide$source; wide$source <- NULL
wide <- as.data.frame(t(wide))   # cell x TF
wide$cell <- rownames(wide)

cellgrp <- grp[rownames(wide)]

# --- per-TF group test (MF vs non-MF control: Healthy) ---
out_rows <- data.frame()
for(tf in tfs){
  if(!(tf %in% colnames(wide))) next
  v <- as.numeric(wide[[tf]]); names(v) <- rownames(wide)
  a <- v[cellgrp[names(v)]=="MF"]; b <- v[cellgrp[names(v)]=="Healthy"]
  if(length(a)<3 || length(b)<3) next
  wt <- wilcox.test(a,b, exact=FALSE)
  cd <- (2*sum(outer(a,b,`-`)>0)+sum(outer(a,b,`-`)==0))/(length(a)*length(b))-1
  out_rows <- rbind(out_rows, data.frame(
    TF=tf, n_MF=length(a), n_Healthy=length(b),
    MF_median=median(a), Healthy_median=median(b),
    delta_median=median(a)-median(b), p_value=wt$p.value, cliffs_delta=cd))
}
out_rows$fdr <- p.adjust(out_rows$p_value, method="BH")
cat("\n=== canonical decoupleR VIPER: MF vs Healthy endothelial TF activity ===\n")
print(out_rows)

write.table(out_rows, file.path(outdir,"03_viper_tf_activity.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(wide, file.path(outdir,"03_viper_tf_activity_percell.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\nWrote 03_viper_tf_activity.tsv (canonical decoupleR)\nDONE\n")
