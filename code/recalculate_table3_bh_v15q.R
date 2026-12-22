#!/usr/bin/env Rscript
# recalculate_table3_bh_v15q.R
# v15q: Table 3 showed six distinct regulon tests, but the legacy BH correction
# counted eight rows. The endothelium-filtered core and proliferation regulons
# contain none of the five mesenchymal genes removed by the filter, so their
# target sets (and all statistics) are identical to the full versions. Count
# each distinct target-set test once, then write the six unique rows used in
# Table 3. Raw p-values, residualized p-values and all effect sizes are unchanged.

base <- "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
infile  <- file.path(base, "03_results/v15q_backup/03e_viper_regulon_filtered_v15p.tsv")
outfile <- file.path(base, "03_results/step1_endo_score/03e_viper_regulon_filtered.tsv")

d <- read.delim(infile, stringsAsFactors = FALSE, check.names = FALSE)

# Verify the two filtered rows are exact duplicates of their full versions.
dup_pairs <- list(
  c("viper_core_filtered", "viper_core_full"),
  c("viper_proliferation_filtered", "viper_proliferation_full")
)
num_cols <- c("raw_delta", "raw_p", "corr_delta", "corr_p",
              "raw_cliff", "corr_cliff", "cor_lib_rho")
for (pair in dup_pairs) {
  a <- d[d$score == pair[1], num_cols]
  b <- d[d$score == pair[2], num_cols]
  stopifnot(nrow(a) == 1, nrow(b) == 1,
            isTRUE(all.equal(as.numeric(unlist(a)), as.numeric(unlist(b)),
                             tolerance = 1e-15, check.attributes = FALSE)))
}

keep <- c(
  "viper_complex_full",
  "viper_complex_filtered",
  "viper_core_full",
  "viper_adhesion_full",
  "viper_adhesion_filtered",
  "viper_proliferation_full"
)
stopifnot(all(keep %in% d$score), length(unique(keep)) == 6)
out <- d[match(keep, d$score), ]
stopifnot(nrow(out) == 6)

out$raw_fdr  <- p.adjust(out$raw_p,  method = "BH")
out$corr_fdr <- p.adjust(out$corr_p, method = "BH")

write.table(out, outfile, sep = "\t", quote = FALSE, row.names = FALSE)

cat("Wrote six distinct regulon tests to", outfile, "\n")
print(out[, c("score", "raw_p", "raw_fdr", "corr_p", "corr_fdr")], digits = 12)
