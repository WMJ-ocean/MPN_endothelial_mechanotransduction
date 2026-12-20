#!/usr/bin/env Rscript
# Extract per-cell sample / donor / disease metadata for GSE241825 endothelial cells
suppressMessages(library(SeuratObject))
obj <- readRDS("_tmp_probe/gse241825.rds")
md <- obj@meta.data
md$cell <- rownames(md)
out <- data.frame(
  cell = md$cell,
  sample = as.character(md$Sample),
  disease = as.character(md[["Disease Status"]]),
  subtype = as.character(md[["baryawno_label_subtype"]]),
  celltype = as.character(md[["Cell Annotations"]]),
  stringsAsFactors = FALSE
)
write.table(out, "03_results/step1_endo_score/sample_map_all_cells.tsv", sep="\t", quote=FALSE, row.names=FALSE)
e <- out[out$celltype == "Endothelial-cells", ]
write.table(e, "03_results/step1_endo_score/sample_map_endo.tsv", sep="\t", quote=FALSE, row.names=FALSE)
cat("endo cells:", nrow(e), " samples:", length(unique(e$sample)), "\n")
print(table(e$sample, e$disease))
cat("\nsubtype labels:/n"); print(table(e$subtype))
